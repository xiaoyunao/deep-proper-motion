"""Transfer checks and estimable directions on historical samples only."""
import os
from pathlib import Path
import numpy as np
import pandas as pd
from .final_model_v211 import CORE,colour
from .unified_model_v212 import support,design,candidate,clean
from .closure_pilot_v210 import frames
from .closure_diagnostics_v210 import positions
from .production_targets_v27 import context
from .io import read_summary,digest,save_json
from . import chromatic_conditions_v29 as conditions

def slope(g):
    g=g.dropna(subset=['predictor','newpar','rawpar','rawperp','newperp','night'])
    if g.physical_id.nunique()<10:return dict(n=len(g))
    a=g[['predictor','rawpar','rawperp','newpar','newperp']].clip(-600,600)
    a-=a.groupby(g.group).transform('mean')
    x=a.predictor.to_numpy()
    w=1/g.groupby('physical_id').night.transform('size').to_numpy()
    if (w*x)@x<1.e-4:return dict(n=len(g))
    q=w*x/((w*x)@x)
    beta=q@a.to_numpy()[:,1:]
    err=pd.DataFrame(q[:,None]*(a.to_numpy()[:,1:]-x[:,None]*beta)).groupby(g.night.to_numpy()).sum()
    return dict(n=len(g),sources=g.physical_id.nunique(),nights=len(err),slope=beta,
           se=np.linalg.norm(err.to_numpy(),axis=0),p68=[np.percentile(np.hypot(g[v+'par'],g[v+'perp']),68) for v in ['raw','new']])

def rank(f):
    a=f[f.kind.isin(CORE)&f.chrom&f.magok&f.geom&f.pointlike].copy()
    a=a[a.groupby('physical_id').kind.transform('size')>=3]
    # Evaluate after source intercept/slope removal at true epochs. No PM labels.
    m=a.groupby('physical_id').observation_time
    dt=a.observation_time-m.transform('mean')
    ss=(dt**2).groupby(a.physical_id).transform('sum')
    x=pd.DataFrame(dict(ke=a.ze*a.dc,kn=a.zn*a.dc,L=a.dc,M=a.dm,
      V=a.magnitude-a.groupby(['physical_id','kind']).magnitude.transform('median')))
    x=x.clip(-5,5).fillna(0.)
    out={}
    for k in CORE:
        y=x.mul(a.kind.eq(k),axis=0)
        c=y-y.groupby(a.physical_id).transform('mean')
        mu=c.mul(dt,axis=0).groupby(a.physical_id).transform('sum').div(ss.where(ss>0),axis=0)
        res=c-mu.mul(dt,axis=0).fillna(0)
        mass=np.linalg.norm(y,axis=0).clip(1.e-20)
        out[k]=dict(before=mass,after_position=np.linalg.norm(c,axis=0)/mass,
              after_motion=np.linalg.norm(res,axis=0)/mass,singular=np.linalg.svd(res/mass,compute_uv=False))
    return out

def run(b):
    old=b/'v2.9';w=b/'v2.12'
    _,models,sha,_=context(b)
    ff=frames(b/'v2.11')
    trial=candidate(b,True)
    out={}
    for label,fn,receipt in [('dr3','dr3','dr3'),('galaxy','galaxies_cg','galaxies_cg'),('qso','pilot','pilot')]:
        p=old/('private_'+fn+'.parquet')
        assert digest(p)==read_summary(old/(receipt+'.json'))['sha']
        a=pd.read_parquet(p,filters=[('role','=','dev')]) if label=='qso' else pd.read_parquet(p)
        if label=='galaxy':
            a=a.loc[a.is_holdout].copy()
            a['pointlike']=False
            a['geom']=a.sec_z.between(1,5)
            a['magok']=False
            a['chrom']=a.supported
        else:
            if label=='dr3':
                path=b/'v2.7/main-production/origins'
                r=pd.concat([pd.read_parquet(path/(n+'.parquet'),columns=['physical_id','magnitude_error_median'],
                         filters=[('physical_id','in',u.physical_id.unique().tolist())]) for n,u in a.groupby('origin')])
                a['magnitude_error_median']=a.physical_id.map(r.drop_duplicates('physical_id').set_index('physical_id').magnitude_error_median)
            a=support(colour(a))
            a['supported']=a.chrom&a.geom
            if label=='qso':out['identifiability']=rank(a)
        z=positions(a,trial,models,ff,design=design)
        conditions.DATA=z
        rows={}
        for k,g in z.groupby('kind'):
            rows[k]=dict(axes=slope(g),partial=conditions.analyse((g.role.iloc[0],k),2) if k in CORE else None)
        out[label]=rows
        print(label,{k:v['axes'].get('slope') for k,v in rows.items() if k in CORE},flush=True)
        save_json(w/'transfer_partial.json',clean(out))
    out['reference']=sha
    save_json(w/'transfer.json',clean(out))

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
