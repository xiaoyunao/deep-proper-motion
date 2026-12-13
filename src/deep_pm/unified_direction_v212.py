"""Evaluate the locked correction after removing persistent single-band centroids."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import os
import numpy as np
import pandas as pd
from .chromatic_model_v29 import residualize
from .unified_model_v212 import design,support,clean,colour
from .production_targets_v27 import context
from .closure_pilot_v210 import frames
from .coordinate_metric import forward_jacobian
from .io import read_summary,save_json,digest

def check(k):
    v=F.loc[F.kind.eq(k)].copy()
    v=v.loc[v.groupby('physical_id').night.transform('nunique')>=2]
    if len(v)<100:return None
    w=1./v.groupby('physical_id').night.transform('size').to_numpy()
    z=v[['ze','zn']].to_numpy()*v.dc.to_numpy()[:,None]
    xy=v[['east','north']].to_numpy()
    a=v[['de','dn']].to_numpy()
    codes=[pd.factorize(v[t])[0] for t in ['physical_id','group']]
    d,err=residualize(np.column_stack([z,xy,xy-a]),w,codes)
    X=d[:,:2]
    y=d[:,2:].reshape(-1,2,2)
    denom=(w[:,None]*X**2).sum()
    if denom<1.e-5:return None
    beta=np.einsum('n,ni,nki->k',w,X,y)/denom
    score=np.einsum('n,ni,nki->nk',w,X,y-beta[None,:,None]*X[:,None,:])/denom
    se=pd.DataFrame(score).groupby(v.night.to_numpy()).sum()
    return dict(n=len(v),sources=v.physical_id.nunique(),groups=v.group.nunique(),nights=len(se),beta=beta,
       se=np.linalg.norm(se,axis=0),p68=np.percentile(np.linalg.norm(y,axis=2),68,axis=0),error=err,information=denom)

def run(b):
    global F
    w=b/'v2.12'
    model=read_summary(w/'lock.json')['model']
    out={}
    _,models,_,_=context(b)
    frame=frames(b/'v2.11')
    for label,p in [('DR3',b/'v2.9/private_dr3.parquet'),('held',b/'v2.9/private_galaxies_cg.parquet'),('QSO',b/'v2.11/private_confirm.parquet')]:
        a=pd.read_parquet(p)
        if label=='held':
            a=a.loc[a.is_holdout&a.supported].copy()
            a['pointlike']=False;a['magok']=False;a['chrom']=True;a['geom']=True
        else:
            # Static terms cancel at fixed band and source; suppress M here only.
            a['magnitude_error_median']=np.nan
            a=support(colour(a))
            a=a.loc[a.chrom&a.geom].copy()
        a=a.loc[a.kind.ne('APO/r')&a.night.notna()].reset_index(drop=True)
        d=design(a,model['terms'])@model['coefficient']
        for k,i in a.groupby('component').indices.items():
            j=forward_jacobian(a.ra_deg.values[i],a.dec_deg.values[i],models[k][0])
            d[i]+=np.linalg.solve(j,frame[k][0][a.gi0.values[i],:,None])[:,:,0]
        a[['de','dn']]=d
        F=a
        kinds=sorted(a.kind.dropna().unique())
        with ProcessPoolExecutor(10) as pool:
            out[label]=dict(zip(kinds,pool.map(check,kinds)))
        print(label,out[label].get('DECam/z'),flush=True)
    save_json(w/'directions.json',clean(out))

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
