"""Input composition of the already-frozen matched star test. No new sky scan.

The source flag partitions are descriptive and were requested after seeing
HLC and GPS1+ differ. They do not select a preferred scientific subset.
"""
from pathlib import Path
import os
import json
import argparse
import numpy as np
import pandas as pd
from v228_stars import sha, save, read, require, PIN, VEC
from deep_pm.metrics_v226 import bootquant

GPS='796a66f1d82eacafdba6ce9451602ecc235eac1b0c7f0408b8d94f6b39bde3e8'


def readout(u):
    n=len(u)
    if n<10:
        return dict(n=n)
    truth=u[['truthE','truthN']].to_numpy(float)
    vec=np.stack([u[p].to_numpy(float)-truth for p in VEC],1)
    speed=np.linalg.norm(vec,axis=2)
    x,j,t=speed.T
    keys,names=pd.factorize(u.origin)
    mad=np.median(abs(vec-np.median(vec,axis=0)),axis=0)
    p68=np.percentile(speed,68,axis=0)
    result=dict(n=n,n_origins=len(names),single=int(u.runs.eq(1).sum()),
          n_gt20=(speed>20.).sum(axis=0),
          lost20=np.sum((x<=20)&(t>20)),gained20=np.sum((x>20)&(t<=20)),
          p68=p68,p95=np.percentile(speed,95,axis=0),median=np.median(vec,axis=0),
          nmad=1.4826*mad,median_mag=u.r.median(),span=u.baseline.median(),
          sigma_ext=np.nanmedian(np.sqrt(np.stack(u.external).reshape(n,2,2).diagonal(axis1=1,axis2=2)),axis=0),
          improve=100.*(1-p68[2]/p68[0]))
    if len(names)>1:
        rng=np.random.default_rng(2285466)
        draws=rng.multinomial(len(names),np.full(len(names),1/len(names)),1200)
        v=np.stack([bootquant(a,keys,draws,p=.68) for a in [x,t]])
        result['origin_95']=np.percentile(100.*(1-v[1]/v[0]),[2.5,97.5])
    return result


def run(a):
    p=a.dir/'private_stars.parquet'
    summary=read(a.dir/'science.json')
    require(summary['baseline_T']==PIN and sha(p)==summary['files'][p.name],'signed cohort')
    stars=pd.read_parquet(p)
    g=stars[stars.use.eq('GPS1+')&stars.common].copy()
    require(g.physical_id.is_unique,'duplicates')
    src=a.root/'v2.11/private_GPS1+.parquet'
    require(sha(src)==GPS,'GPS identity')
    b=pd.read_parquet(src,columns=['matched','ground_id','Flag','other_e','other_n','r'],use_threads=False)
    h=b[b.matched].set_index('ground_id',verify_integrity=True).reindex(g.physical_id)
    g['flag']=pd.to_numeric(h.Flag,errors='coerce').fillna(-1).to_numpy(dtype=int)
    require((g.flag>=0).sum()>0,'no original flags')
    g['gps_r']=h.r.to_numpy(float)
    joint=h.other_e.notna().values & h.other_n.notna().values
    delta=g[['truthE','truthN']].to_numpy(float)-h[['other_e','other_n']].to_numpy(float)
    result=dict(script=sha(__file__),panel=sha(p),reference=GPS,release=PIN,
        seed=2285466,reps=1200,method='GPS1+ input flags on fixed X/J/T-common subset only',
        n=int(len(g)),linked=int(joint.sum()),max_ref_delta=float(np.max(abs(delta[joint]))),
        original_roles=int(len(stars)),order=['X','J','T'],samples={})
    for label,mask in [('all',np.ones(len(g),bool)),('21',g.r.ge(21)&g.r.lt(22)),
                       ('22',g.r.ge(22)&g.r.lt(23))]:
        v=g[mask]
        item=readout(v)
        np.testing.assert_allclose(item['p68'],[summary['stars']['by_ref']['GPS1+'][label]['scores'][j]['p68']
                    for j in 'XJT'],atol=1e-9,rtol=0.)
        item['inputs']={str(flag):readout(q) for flag,q in v.groupby('flag')}
        item['external_same_mag']=readout(v[np.floor(v.gps_r)==np.floor(v.r)])
        require(sum(r['n'] for r in item['inputs'].values())==len(v),'funnel')
        result['samples'][label]=item
    save(a.out,result)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,required=True)
    p.add_argument('--dir',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    require(os.getenv('SLURM_JOB_ID') and __debug__,'allocated node only')
    os.umask(0o077)
    run(a)
