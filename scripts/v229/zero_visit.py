"""Read-only replay of signed T members. Persist only private extracted visits and pair statistics."""
from pathlib import Path
import json,os,time,resource,hashlib
import pandas as pd,numpy as np
import pyarrow.parquet as pq
from deep_pm import wideaudit_v227 as a
from deep_pm.produce_v227 import r,grid
from deep_pm.catalogue_v227 import Catalogue
from deep_pm.chromatic_visits_v29 import native
from deep_pm.production_targets_v27 import physical_groups
from deep_pm.astrometry import project
from deep_pm.io import read_summary
from astropy.utils import iers
import v228_gaia as ga
from v228_replay import correction
import healpy as hp
iers.conf.auto_download=False
b=Path(os.environ['b']);d=Path(os.environ['v'])/'zero';KEY='physical_id'
def log(*args):
    print('visit',int(time.monotonic()),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,*args,flush=True)
def choose(q,g):
    # Deterministic, no residual, PM, error or motion-derived selection.
    z=pd.read_csv(d/'partition.csv',index_col=0)
    z['gaia']=g.groupby('partition').size().reindex(z.index).fillna(0)
    z['decam']=q.cam.astype(str).str.contains('decam|c4d',case=False).groupby(q.partition).sum().reindex(z.index).fillna(0)
    z=z.loc[(z.nvis<=z.nvis.quantile(.85))&(z.decam>=100)].copy()
    z['bright_per']=z.bright/(z.nvis+7e5)
    keys=[]
    for name in ['gaia','red','bright_per','m','gaia','faint']*2:
        choices=z[(~z.index.isin(keys))&~z.index.str.split('-').str[0].isin([k.split('-')[0] for k in keys])]
        if len(choices):keys.append(choices[name].idxmax())
    return keys
def load(key):
    ga.IDS=PANEL.loc[PANEL.partition.eq(key)].index.tolist()
    t,v,sign=ga.extract(key)
    assert len(t)==len(ga.IDS)
    for c in ('E','N','r','nfit'):
        np.testing.assert_allclose(t[c].to_numpy(float),PANEL.loc[t.physical_id,c].to_numpy(float),rtol=0,atol=1.e-6,equal_nan=True)
    v['origin']=v.physical_id.map(PANEL.origin)
    v['key_id']=v.physical_id.map(t.set_index(KEY).key_id)
    v['star']=v.physical_id.map(PANEL.star)
    v['label']=v.physical_id.map(PANEL.label)
    v['block']=v.physical_id.map(PANEL.block)
    v['obs_type']=np.where(v.label=='Gaia','star','qso')
    v['part']=key
    return v,sign
def phot(origin):
    f=VIS.loc[VIS.origin.eq(origin)&VIS.key_id.ge(0)]
    if origin not in REG:return None
    entry=REG[origin]
    path=Path(entry['source'])
    if not (path/'detections.csv').exists(): return None
    if (path/'detections.csv').stat().st_size>800*1024**2:return None
    m=native(path,entry,set(f.detection_id),indexed=True)
    assert m.detection_id.is_unique
    return m.reindex(columns=['detection_id','magnitude','magnitude_error','morphology','fwhm','airmass'])
def replay(f):
    f=f.reset_index(drop=True)
    k=int(f.component.iloc[0]);m=r.prod.CTX[1][k]
    center,J,(y,t,c,j,net,p),local,support,_,_,_=r.panels(f,False)
    direct,on=correction(f,r.prod.CTX[2])
    raw=project(f.ra_deg,f.dec_deg,center)
    zero=m[2][f.gi0.to_numpy(int)]
    inverse=np.linalg.inv(j)
    np.testing.assert_allclose(raw-zero-(j@sum(direct.values())[...,None])[...,0],J,atol=.0001,rtol=0)
    np.testing.assert_allclose(y,J-(j@local[:,0,:,None])[...,0],atol=.0001,rtol=0)
    assert f.time_scale.eq('TT').all()
    for key,D in direct.items():
        f[key+'_on']=on[key]
        f[key+'E'],f[key+'N']=D.T
    f['refE'],f['refN']=(inverse@zero[...,None])[...,0].T
    f['localE'],f['localN']=local[:,0].T
    f['active']=support[:,0]>0
    # QSO unknown constant position cancels within source and across early-late endpoints.
    # Gaia propagated on the exact same members as v2.28; factor shares the same five variates.
    base=np.array(pd.DataFrame(y).groupby(f.physical_id).transform('mean'))
    factor=np.zeros((len(f),2,5))
    sel=f.label.eq('Gaia').to_numpy()
    if sel.any():
        a,fac=ga.apparent(f.loc[sel,'observation_time'].to_numpy(float),G.loc[f.loc[sel,'physical_id']])
        factor[sel]=fac;base[sel]=project(*ga.sphere(a),center)
    for stage,pos in [('raw',raw),('ref',raw-zero),('J',J),('T',y)]:
        f[stage+'e'],f[stage+'n']=(inverse@(pos-base)[...,None])[...,0].T
    f['mjd']=f.observation_time
    f['sec']=np.where(f.geom,np.sqrt(1+f.ze**2+f.zn**2),np.nan)
    # First valid-geometry measurement of first and last distinct physical group.
    f['epoch']=np.where(f.survey.eq('SDSS'),f.exposure_id.astype(str),f.night.astype(str))
    h=f[f.geom].sort_values(['mjd','detection_id']).drop_duplicates(['physical_id','kind','epoch'])
    ij=h.reset_index().groupby(['physical_id','kind'])['index'].agg(['first','last'])
    ij=ij[ij['first']!=ij['last']]
    u,w=ij['first'].values,ij['last'].values
    pair=f.loc[u].reset_index(drop=True).copy()
    pair['epoch2']=f.epoch.to_numpy()[w]
    pair['dt']=f.mjd.to_numpy()[w]-f.mjd.to_numpy()[u]
    for k0 in ('raw','ref','J','T'):
        for axis in 'en':
            z=f[k0+axis].to_numpy();pair[k0+axis]=z[w]-z[u]
    for col in ('ze','zn','sec','group','fwhm','magnitude'):
        pair[col+'2']=f[col].to_numpy()[w]
    # Actual repeat model and aligned 48 common perturbations, propagated as differences.
    # Colour factors share the same source. Include Gaia in observed-minus-predicted differences.
    sigma=f[['sigma_east_mas','sigma_north_mas']].to_numpy(float)
    scale,floor=np.array([LAW.get(kind,[1.,50.]) for kind in f.kind]).T
    ss=(scale[:,None]*sigma)**2+floor[:,None]**2
    meas=np.eye(2)[None,:,:]*(ss[u]+ss[w])[:,:,None]
    dnet=net[w]@inverse[w].transpose(0,2,1)-net[u]@inverse[u].transpose(0,2,1)
    dnet-=dnet.mean(1,keepdims=True)
    common=dnet.transpose(0,2,1)@dnet/47
    cp=inverse[w]@p[w]-inverse[u]@p[u]
    gf=factor[w]-factor[u]
    tot=meas+common+cp@cp.transpose(0,2,1)+gf@gf.transpose(0,2,1)
    for name,x in [('sig',tot),('network',common),('measurement',meas),('ext',gf@gf.transpose(0,2,1))]:
        pair[name+'E']=x[:,0,0];pair[name+'N']=x[:,1,1];pair[name+'EN']=x[:,0,1]
    return f,pair
def main():
    global PANEL,G,REG,VIS,LAW
    assert __debug__ and os.environ.get('SLURM_JOB_ID')
    a._init()
    ga.CAT=a.CAT=Catalogue(b/'v2.27/release.json')
    assert ga.CAT.signature==ga.PIN
    dst=d/'visits.parquet';pairs=d/'pairs.parquet';proof=d/'visits.json'
    if proof.exists():
        s=read_summary(proof);assert s['hash']==[ga.sha(dst),ga.sha(pairs)] and s['script']==ga.sha(__file__)
        return
    q=pd.read_parquet(b/'v2.28/census/qso.parquet',columns='physical_id partition role cam fresh clean_spec seen25 seen26 pointlike origin nfit E N r star ra_deg dec_deg'.split())
    control=q.role.eq('control')&q.clean_spec&~q.seen25&~q.seen26
    q=q[q.fresh|control].copy()
    q['label']=np.where(q.fresh,'first','control')
    path=b/'v2.28/gaia/private_gaia.parquet'
    assert ga.sha(path)==read_summary(path.with_suffix('.json'))['private_hash']
    G=pd.read_parquet(path).set_index(KEY)
    G['label']='Gaia';G['star']=np.nan
    keys=choose(q,G)
    keep=['partition','origin','label','r','star','ra_deg','dec_deg','nfit','E','N']
    PANEL=pd.concat([q.set_index(KEY)[keep],G[keep]])
    PANEL=PANEL[PANEL.partition.isin(keys)].copy()
    PANEL['block']=hp.ang2pix(8,PANEL.ra_deg,PANEL.dec_deg,lonlat=True)
    assert PANEL.index.is_unique
    log('parts',keys,'panel',PANEL.label.value_counts().to_dict())
    del q
    n=int(os.getenv('ZERO_CPUS','6'))
    rawpass=d/'signed_visits.parquet'
    if rawpass.exists():
        VIS=pd.read_parquet(rawpass)
        assert set(VIS.physical_id)==set(PANEL.index) and set(VIS.part)==set(keys)
        items=[]
        for key in keys:
            path=ga.CAT.bound(key)
            ids=VIS.loc[VIS.part.eq(key),'physical_id'].unique().tolist()
            t=ga.read_subset(path,ids,['physical_id','nfit','member_sha'])
            v=VIS[VIS.part.eq(key)]
            assert len(v)==t.nfit.sum()
            sig=v.groupby(KEY,sort=False).detection_id.apply(lambda s:hashlib.sha256('\n'.join(s).encode()).hexdigest())
            np.testing.assert_array_equal(t.member_sha,sig.reindex(t[KEY]))
            rec=ga.CAT.records[key]
            vis=read_summary(a.verified(path.parent/'read.json',rec['input']))['panel']
            items.append((None,(rec['sha256'],vis)))
        log('reuse cached visit membership',len(VIS))
    else:
        with ga.FORK.Pool(n,initializer=ga.init) as pool:items=pool.map(load,keys)
        VIS=pd.concat([item[0] for item in items],ignore_index=True)
    assert VIS.detection_id.is_unique
    assert len(VIS)==PANEL.nfit.sum()
    log('visit index',len(VIS),VIS.kind.value_counts().to_dict())
    rawpass=d/'signed_visits.parquet'
    if not rawpass.exists():VIS.to_parquet(rawpass,index=False)
    REG={e['core']:e for e in read_summary(b/'v2.4/joint/registration/private_full_coordinate_plan.json')['cores']}
    count=VIS[VIS.key_id>=0].drop_duplicates('physical_id').groupby(['part','origin'],observed=True).size().reset_index(name='n')
    origins=count.sort_values('n',ascending=False).drop_duplicates('part').origin.unique().tolist()
    with ga.FORK.Pool(min(n,4),initializer=ga.init) as pool:photometry=pool.map(phot,origins)
    ph=[x for x in photometry if x is not None]
    if not ph:
        p=b/'v2.12/private_confirm.parquet'
        if p.exists() and 'detection_id' in pq.ParquetFile(p).schema_arrow.names:
            assert ga.sha(p)==read_summary(p.with_name('confirmation.json'))['sha']
            fam=['detection_id','magnitude','magnitude_error','morphology','fwhm','airmass']
            sample=pd.read_parquet(p,columns=[k for k in fam if k in pq.ParquetFile(p).schema_arrow.names])
            ph=[sample[sample.detection_id.isin(VIS.detection_id)].reindex(columns=fam)]
            log('fallback v2.12',len(ph[0]))
    if ph:
        VIS=VIS.merge(pd.concat(ph,ignore_index=True).drop_duplicates('detection_id'),on='detection_id',how='left',validate='one_to_one')
    else:
        for name in ('magnitude','magnitude_error','morphology','fwhm','airmass'):VIS[name]=np.nan
    log('photometry',len(ph),int(VIS.magnitude.notna().sum()))
    VIS.to_parquet(d/'native_visits.parquet',index=False)
    a.BATCH={k:t for k,t in a._batch_map(a.CAT).items() if k in set(VIS.audit_batch)}
    r.base()
    group,_,component,index=physical_groups(VIS,r.prod.CTX[0])
    for x,y in [(group,VIS.group),(component,VIS.component),(index,VIS.gi0)]:np.testing.assert_array_equal(x,y)
    a._networks(VIS,min(4,n),r,grid)
    log('network loaded')
    from deep_pm.count_v227 import read
    LAW=read('v226_error')['law'];assert len(LAW)
    frames=[];ps=[]
    for k,f in VIS.groupby('component'):
        pieces = (f.physical_id != f.physical_id.shift()).cumsum()//1200
        for _,g in f.groupby(pieces):
            z,p=replay(g)
            frames.append(z);ps.append(p)
    x=pd.concat(frames,ignore_index=True);y=pd.concat(ps,ignore_index=True)
    log('saved',len(x),len(y),len(LAW))
    x.to_parquet(dst,index=False);y.to_parquet(pairs,index=False)
    proof.write_text(json.dumps(dict(keys=keys,release=ga.PIN,hash=[ga.sha(dst),ga.sha(pairs)],parts=[x[1] for x in items],
         script=ga.sha(__file__),visits=len(x),pairs=len(y),law=len(LAW))))
if __name__=='__main__':main()
