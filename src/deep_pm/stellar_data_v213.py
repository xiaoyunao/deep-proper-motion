"""Rejoin the immutable J owners to selected visits. Execute on scratch via Slurm only."""
import os
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from bisect import bisect_left
import numpy as np
import pandas as pd
import duckdb
from astropy.io import fits
from scipy.spatial import cKDTree
from .stellar_inventory_v213 import B,W,BASE
from .io import digest,read_summary,save_json
from .chromatic_visits_v29 import native,geometry,key,SDSS
from .unified_selection_v27 import physical_row
from .chromatic_stars_v29 import FIELDS,ERRORS,CORR,sky_basis,MAS_PER_RADIAN
from . import unified_sources_v212 as prod

D=W/'visits'
ROOT=B/'v2.12/production'
ID='physical_id'

def labels():
    used=set()
    for v in (9,10,11,12):
        d=B/f'v2.{v}'
        p=d/('private_pilot.parquet' if v==9 else 'private_confirm.parquet')
        assert digest(p)==read_summary(d/('pilot.json' if v==9 else 'confirmation.json'))['sha']
        used.update(pd.read_parquet(p,columns=[ID])[ID].unique())
    q=pd.read_parquet(B/'v2.9/adopted/v2.8/adoption/science/private_spectra.parquet',
        columns=['external','q','reference_r','xiao_pm_e','xiao_pm_n','nsc_pm_e','nsc_pm_n','valid'])
    q=q[q.valid].dropna(subset=['external']).drop_duplicates('external',keep=False).rename(columns={'external':ID,'reference_r':'refmag'})
    q['sample']=np.where(q[ID].isin(used),'old','QSO')
    frames=[q]
    for name in ['HLC','GPS1+']:
        h=pd.read_parquet(B/f'v2.11/private_{name}.parquet')
        h=h[h.matched].dropna(subset=['ground_id']).drop_duplicates('ground_id',keep=False)
        h=h[['ground_id','r','other_e','other_n','error_e','error_n']].rename(columns={'ground_id':ID,'r':'refmag'})
        h['sample']=name
        frames.append(h)
    z=pd.concat(frames).drop_duplicates(ID).set_index(ID)
    return z

def match(g,f):
    good=g.dropna(subset=['ra','dec','pmra','pmdec']).copy()
    if len(good)<2 or len(f)<2:return
    x=sky_basis(good.ra,good.dec)
    pos=x[:,0]-.5*np.einsum('nij,ni->nj',x[:,1:],good[['pmra','pmdec']].to_numpy())/MAS_PER_RADIAN
    y=sky_basis(f.jra,f.jdec)[:,0]
    d,i=cKDTree(pos).query(y,k=2)
    a,b=cKDTree(y).query(pos,k=2)
    ix=i[:,0]
    ok=(d[:,0]*MAS_PER_RADIAN<250)&(d[:,1]*MAS_PER_RADIAN>1000)&(b[ix,0]==np.arange(len(y)))&(a[ix,1]*MAS_PER_RADIAN>1000)
    ok &= (good.ruwe.lt(1.4)&good.phot_g_mean_mag.between(16,20)&good.astrometric_params_solved.eq(31)).to_numpy()[ix]
    ok &= f.r.gt(15)&f['sample'].isna()
    f.loc[ok,'gid']=good.source_id.astype(str).to_numpy()[ix[ok]]
    f.loc[ok,'sample']='Gaia'

EXTRA_MATCH=None
LIMITS={'QSO':99999,'old':60,'HLC':400,'GPS1+':350,'Gaia':1300,'NSConly':120,'noSDSS':75,'other':30}

def targets(n):
    p=B/'v2.7/main-production/origins'/(n+'.parquet')
    a=ROOT/'owners'/p.name
    b=ROOT/'delta'/p.name
    assert digest(p)==read_summary(p.with_suffix('.json'))[p.name]
    assert digest(a)==prod.OWN['origins'][n][1] and digest(b)==read_summary(b.with_suffix('.json'))['sha']
    t=pd.read_parquet(p,columns=[ID,'fit_ids','ids','r','mode','span_years','magnitude_error_median','pm_e','pm_n'],
                      filters=[('status','=','finite')],use_threads=False)
    y=pd.read_parquet(b,columns=[ID,'ra_deg','dec_deg','cov4','pm_e','pm_n','pointlike','obs_gi','colour_support','scan_zone'],use_threads=False)
    y.columns=[ID,'jra','jdec','cov4','je','jn','point','obs_gi','chrom','zone']
    t=t.merge(pd.read_parquet(a,use_threads=False),on=ID,validate='1:1')
    t=t[~(t.reference_used|t.holdout_reference)]
    t=t.merge(y,on=ID,validate='1:1').join(LABEL,on=ID)
    t['gid']=''
    src=Path(prod.REG[n]['source'])
    tags={k:v for steps in read_summary(src/'run_manifest.json')['stages'].values() if steps[-1]['state']=='completed' for k,v in steps[-1]['outputs'].items()}
    if tags.get('validation/gaia.csv') and (EXTRA_MATCH is None or (src/'validation/gaia.csv').is_file()):
        p=src/'validation/gaia.csv'
        assert digest(p)==tags['validation/gaia.csv']
        match(pd.read_csv(p,dtype={'source_id':'int64'},low_memory=False),t)
    elif EXTRA_MATCH is not None:EXTRA_MATCH(t,prod.REG[n]['spec'])
    t.loc[t['sample'].eq('QSO')&('fresh' not in SEL[n]['roles']),'sample']='old'
    z=pd.util.hash_pandas_object(t[ID],index=False)
    t['sample']=t['sample'].fillna(pd.Series(np.select([t['mode'].str.startswith('nsc'),~t.chrom],['NSConly','noSDSS'],'other'),index=t.index))
    t=t[z.groupby(t['sample']).rank(method='first')<=t['sample'].map(LIMITS)].copy()
    for i,ax in [(5,'e'),(15,'n')]:t['jse'+ax]=t.cov4.map(lambda x:np.sqrt(x[i]))
    return t.drop(columns='cov4')

def archive(n):
    try:return materialize(n)
    except FileNotFoundError as err:
        if EXTRA_MATCH is None:raise
        print('unavailable input',n,err,flush=True)
        return n

def materialize(n):
    p=D/(n+'.parquet')
    if p.exists():
        assert digest(p)==read_summary(p.with_suffix('.json'))['sha']
        return
    t=targets(n)
    src=Path(prod.REG[n]['source'])
    g=pd.read_parquet(W/'active'/(n+'.parquet'))
    cache=B/'v2.6/visits'/p.name
    assert digest(cache)==read_summary(cache.with_suffix('.json'))['sha256']
    h=pd.read_parquet(cache,use_threads=False)
    h=h[h.is_holdout & (pd.util.hash_pandas_object(h.reference,index=False)%5==0)]
    flag=B/'v2.7/reference-flags'/(n+'.json')
    mark=read_summary(flag)
    if mark['rejected']:
        assert digest(flag.with_suffix('.parquet'))==mark['amendment']
        h=h[~h.detection_id.isin(pd.read_parquet(flag.with_suffix('.parquet')).detection_id)]
    g=pd.concat([g.assign(sample='ref'),h[['reference','detection_id']].assign(sample='held')],ignore_index=True)
    g[ID]='gal:'+g.reference.astype(str)
    x=t.explode('ids').rename(columns={'ids':'detection_id'})
    x['member']=x.detection_id.isin(t.fit_ids.explode())
    assert x.member.sum()==t.fit_ids.map(len).sum()
    z=pd.concat([x.drop(columns=['fit_ids']),g.assign(member=True)],ignore_index=True)
    assert z.detection_id.is_unique
    v=native(src,prod.REG[n],set(z.detection_id),indexed=True)
    assert len(v)==len(z)
    v=v.merge(z,on='detection_id',validate='1:1')
    v['origin']=n
    v.to_parquet(p.with_suffix('.part'),compression='zstd',index=False)
    p.with_suffix('.part').replace(p)
    save_json(p.with_suffix('.json'),dict(sha=digest(p),code=digest(Path(__file__)),anchor=BASE))

def active():
    d=W/'active'
    if (d/'done.json').exists():return
    d.mkdir(exist_ok=True)
    chosen=pd.DataFrame({'source_core':list(SEL)})
    tables=[]
    dirs={ (B/c['folder']).parent.parent/'graph/reference.duckdb' for c in read_summary(B/'v2.7/main-production/adopted_reference.json')['components']}
    for dbfile in sorted(dirs):
        with duckdb.connect(str(dbfile),read_only=True) as db:
            db.execute('set threads=40')
            db.register('chosen',chosen)
            a=db.sql('SELECT source_core,reference,detection_id FROM active SEMI JOIN chosen USING(source_core)').df()
            print('active',len(a),flush=True)
            tables.append(a)
    for n,g in pd.concat(tables).groupby('source_core'):
        g[['reference','detection_id']].to_parquet(d/(n+'.parquet'),index=False)
    assert all((d/(n+'.parquet')).exists() for n in SEL)
    save_json(d/'done.json',dict(anchor=BASE,selection=digest(W/'private_selection.json')))

def lookup(task):
    p,ids=task
    with fits.open(p,memmap=True) as f:
        t=f[1].data
        i=pd.Index(np.asarray(t['SOURCE_ID'],dtype='int64')).get_indexer(ids)
        assert (i>=0).all()
        return pd.DataFrame({k:np.asarray(t[k][i],float) for k in FIELDS+ERRORS+[c for a,b,c in CORR]+
            ['REF_EPOCH','IPD_FRAC_MULTI_PEAK','NON_SINGLE_STAR','DUPLICATED_SOURCE','VISIBILITY_PERIODS_USED','RUWE','ASTROMETRIC_EXCESS_NOISE_SIG']},index=ids.astype(str))

def run():
    global SEL,LABEL
    assert digest(B/'v2.12/release.json')==BASE
    SEL=read_summary(W/'private_selection.json')['entries']
    D.mkdir(exist_ok=True)
    active()
    prod.setup(B)
    LABEL=labels()
    print('paired inputs',LABEL['sample'].value_counts(),flush=True)
    with ProcessPoolExecutor(28,mp_context=get_context('fork')) as pool:
        missing=[]
        for i,failed in enumerate(pool.map(archive,SEL)):
            if failed:missing.append(failed)
            if i%25==0:print('processed',i,flush=True)
    if missing:
        SEL={k:v for k,v in SEL.items() if k not in missing}
        save_json(W/'private_selection.json',dict(entries=SEL,missing=missing,anchor=BASE))
    a=pd.concat([pd.read_parquet(D/(n+'.parquet'),columns=['gid','sample',ID]).drop_duplicates(ID) for n in SEL])
    print('targets',a['sample'].value_counts(),flush=True)
    ids=pd.Index(a.gid.dropna().loc[lambda s:s!=''].unique().astype('int64'))
    paths=sorted(Path('/global/cfs/cdirs/cosmo/data/gaia/dr3/fits').glob('GaiaSource_*.fits'))
    ends=[int(p.stem.split('-')[-1]) for p in paths]
    by=np.array([bisect_left(ends,x) for x in ids.to_numpy()>>43])
    with ProcessPoolExecutor(12,mp_context=get_context('fork')) as pool:
        dr=pd.concat(pool.map(lookup,[(paths[i],ids[by==i]) for i in np.unique(by)]))
    dr.to_parquet(W/'private_truth.parquet')
    print('Gaia',len(dr),flush=True)

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run()
