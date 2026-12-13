"""Signed parent projection. Geometry, valid fit and both surveys are independent gates."""
import os
import duckdb
import numpy as np
import pandas as pd
from .io import digest,read_summary,save_json
from .final_model_v211 import checked
from .production_science_v27 import density

def lookup(b,ids):
    w=b/'v2.10/scope'
    assert digest(w/'scope.json')==checked(b)['scope']
    paths=[]
    for name,sha in read_summary(w/'scope.json')['parts'].items():
        p=w/name
        assert read_summary(p.with_suffix('.json'))['sha']==sha and p.is_file()
        paths.append(str(p))
    with duckdb.connect() as db:
        db.execute("set threads=36")
        db.execute("set memory_limit='80GB'")
        db.read_parquet(paths).create_view('z')
        db.register('wanted',pd.DataFrame({'physical_id':ids.dropna().unique()}))
        res=db.sql("""select physical_id,zone,(sdss_runs>0) as early,nsc_member as late,
            mode,status,span_years,se_e as master_e,se_n as master_n, r as observed_r,
            sdss_runs,nsc_nights from z semi join wanted using(physical_id)""").fetchdf()
    assert res.physical_id.is_unique
    return res

def hist(frame,x,y,xe,ye):
    # Histogram stays at the old resolution. Statistics use twice the bin width.
    out=density(frame,x,y,xe,ye)
    out['trend']=density(frame,x,y,xe[::2],ye)['trend']
    return out

def subsets(f):
    both=f.early & f.late & f.status.eq('finite')
    assert (both==f['mode'].str.startswith('joint')).all()
    return {'xiao':f.loc[f.zone.eq(3)&both].dropna(subset=['xiao_pm_e','xiao_pm_n']),
            'nsc':f.loc[f.zone.isin([1,3])].dropna(subset=['nsc_pm_e','nsc_pm_n'])}

def run(b):
    from .production_science_v27 import science_stats,PAIRED_R_EDGES
    from .closure_readout_v210 import sky
    w=b/'v2.11'
    a=b/'v2.9/adopted/v2.8/adoption/science/private_spectra.parquet'
    old=read_summary(b/'v2.10/pairs.json')
    assert old['sha']['spectra']==digest(a)
    f=pd.read_parquet(a)
    f=f[f.valid & np.isfinite(f.pm_e+f.pm_n)].copy()
    assert f.external.is_unique and f.q.is_unique
    z=lookup(b,f.external)
    f=f.merge(z.rename(columns={'physical_id':'external','mode':'catalogue_mode'}),on='external',validate='one_to_one',how='left')
    assert f['mode'].eq(f.catalogue_mode).all() and f.status.eq('finite').all()
    np.testing.assert_allclose(f.r,f.observed_r,equal_nan=True)
    rows=[]
    maps={}
    for name,paired in subsets(f).items():
        x,y=name+'_pm_e',name+'_pm_n'
        layers={'inside':paired} if name=='xiao' else {'footprint':paired,'outside_scan':paired[paired.zone==1],'inside':paired[paired.zone==3]}
        for region,g in layers.items():
            for mode in ['joint',*sorted(g['mode'].unique())]+(['all'] if name=='nsc' else []):
                part=g if mode=='all' else g[g['mode'].str.startswith('joint') if mode=='joint' else g['mode'].eq(mode)]
                for interval,p in part.groupby(pd.cut(part.r,PAIRED_R_EDGES,right=False),observed=True):
                    val=science_stats(p.pm_e,p.pm_n)
                    ext=science_stats(p[x],p[y])
                    if region!='outside_scan':
                        prev=next(t for t in old['rows'] if (t['region'],t['mode'],t['mag'])==(region,mode,interval.left))[name]
                        assert prev['ours']['n']==len(p)
                        if len(p)>=5:
                            np.testing.assert_allclose([val['radial_p68'],ext['radial_p68']],
                                    [prev['ours']['radial_p68'],prev[name]['radial_p68']],atol=1.e-8)
                    rows.append(dict(region=region,mode=mode,comparison=name,mag=interval.left,ours=val,external=ext))
        h=paired[paired.r.between(21,23.5,inclusive='left')]
        layers={'multi':h[h['mode']=='joint_multi_epoch']} if name=='xiao' else {
            'joint':h[h['mode'].str.startswith('joint')],'nsc_only':h[h['mode']=='nsc_only']}
        for label,p in layers.items():
            maps[name+'_'+label]=sky(p,64,['pm',name+'_pm'])
        print(name,len(h),flush=True)
    save_json(w/'pairs.json',dict(rows=rows,spectra=digest(a),scope=checked(b)['scope'],parent=len(f)))
    save_json(w/'sky.json',maps)

if __name__=='__main__':
    from pathlib import Path
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
