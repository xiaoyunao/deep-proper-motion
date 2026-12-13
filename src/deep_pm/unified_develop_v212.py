"""Reconcile historical stationarity residuals and real free-motion predictions."""
from pathlib import Path
import os
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
import duckdb
from . import closure_pilot_v210 as pilot
from .astrometry import years
from .coordinate_metric import design_matrix,fit_vector_motion,native_covariance,forward_jacobian
from .closure_check_v210 import sandwich
from .closure_scope_v210 import locate,read_scope
from .final_trial_v211 import stars
from .final_model_v211 import CORE,colour
from .production_targets_v27 import context
from .io import digest,read_summary,save_json
from .unified_model_v212 import support,candidate,design,trends,clean
from .chromatic_visits_v29 import key

def cross(x,f):
    x=pd.DataFrame(x,index=f.index)
    n=f.groupby('physical_id').night.transform('size')-f.groupby(['physical_id','night']).night.transform('size')
    return x.to_numpy()-((x.groupby(f.physical_id).transform('sum')-
          x.groupby([f.physical_id,f.night]).transform('sum')).div(n,axis=0)).to_numpy()

def proj(z,y):
    return np.stack([(z*y).sum(1),z[:,0]*y[:,1]-z[:,1]*y[:,0]],1)

def reconcile(data,fit,models,w):
    from .closure_diagnostics_v210 import positions
    assert digest(w/'private_positions.parquet')==read_summary(w/'decision.json')['positions']
    prior=pd.read_parquet(w/'private_positions.parquet',filters=[('role','=','fresh')])
    f=data.loc[data.physical_id.isin(prior.physical_id)].copy()
    a=positions(f,fit,models,pilot.RESPONSE)
    np.testing.assert_array_equal(a.physical_id,prior.physical_id)
    a['Z']=prior.Z.to_numpy()
    z=a[['ze','zn']].to_numpy()/a.tan.to_numpy()[:,None]
    raw=a[['rawe','rawn']].to_numpy()
    new=a[['newe','newn']].to_numpy()
    pred=a[['prediction_e','prediction_n']].to_numpy()
    direct=z*(a.predictor*a.kind.map({k:x for (k,t),x in zip(fit['terms'],fit['coefficient'])}).fillna(0.)).values[:,None]
    out=dict(moving=sandwich(a,CORE),direct_perp_max=abs(proj(z,direct)[:,1]).max(),
             closure_max=np.nanmax(abs(new-raw+cross(pred,a))))
    for tag,d in [('direct',cross(direct,a)),('reference',cross(pred-direct,a)),('fixed',pred)]:
        a[['newpar','newperp']]=proj(z,raw-d)
        out[tag]=sandwich(a,CORE)
    np.testing.assert_allclose(out['moving']['point'],read_summary(w/'decision.json')['geometry']['point'],atol=1.e-6)
    return out

def loo(x,t,c,a,train):
    u=t[train];v=t[~train]
    old=fit_vector_motion(x[train],u,c[train],2015.5)
    shift=np.einsum('nip,pmj,mj->ni',design_matrix(v,2015.5),old.influence,a[train])
    fixed=fit_vector_motion((x-a)[train],u,c[train],2015.5,frozen_weight=old.weight)
    new=fit_vector_motion((x-a)[train],u,c[train],2015.5)
    return (x[~train]-old.predict(v),a[~train]-shift,
            fixed.predict(v)-old.predict(v)+shift,new.predict(v)-fixed.predict(v))

def one(idx):
    f,m,direct=DATA
    g=f.iloc[idx]
    t=years(g.observation_time)
    k=int(g.component.iloc[0])
    j=forward_jacobian(g.ra_deg,g.dec_deg,m[k][0])
    c=j@native_covariance(g[['sigma_east_mas','sigma_north_mas']],50.)@j.transpose(0,2,1)
    a=(j@direct[idx,:,None])[:,:,0]+pilot.RESPONSE[k][0][g.gi0.to_numpy()]
    x=g[['cx','cy']].to_numpy()
    out=[]
    nt=g.night.to_numpy()
    z=g[['ze','zn']].to_numpy()
    z=z/np.maximum(1.e-8,np.linalg.norm(z,axis=1)[:,None])
    for night in np.unique(nt[g.kind.isin(CORE)]):
        train=nt!=night
        if np.ptp(t[train])<.1:continue
        same=(g.kind.to_numpy()[~train,None]==g.kind.to_numpy()[train][None,:])&(z[~train]@z[train].T<.95)
        raw,a0,err,nl=loo(x,t,c,a,train)
        q=np.linalg.inv(j[~train])
        def sky(v):return proj(z[~train],(q@v[:,:,None])[:,:,0])
        r=sky(raw);ch=sky(a0);dif=sky(nl)
        out.append(pd.DataFrame(np.column_stack([r,ch,dif,np.linalg.norm(err,axis=1),same.any(1)]),
           columns=['p','q','dp','dq','np','nq','err','same']).assign(kind=g.kind.to_numpy()[~train]))
    return pd.concat(out) if out else None

def summary(g):
    v=g[['p','q']].to_numpy();d=g[['dp','dq']].to_numpy();a=g[['np','nq']].to_numpy()
    return dict(n=len(g),closure=g.err.max(),nonlinear=np.percentile(abs(a),[50,95],axis=0),
       change=np.percentile(d,[16,50,84],axis=0),orth=np.median(abs((v-d-a)[:,1])),
       p68=[np.percentile(np.linalg.norm(y,axis=1),68) for y in [v,v-d,v-d-a]])

def run(b):
    global DATA
    old=b/'v2.11';w=b/'v2.12'
    _,models,h,_=context(b)
    pilot.RESPONSE=pilot.frames(old)
    fit=read_summary(old/'core.json')
    path=old/'private_confirm.parquet'
    assert digest(path)==read_summary(old/'confirmation.json')['sha']
    data=colour(pd.read_parquet(path))
    a=reconcile(data,fit,models,old)
    print('Replayed',a,flush=True)
    save_json(w/'operator.json',clean(a))
    variants={name:candidate(b,name=='combined') for name in ('core','combined')}
    f=support(data)
    ids=f.loc[f.supported,'physical_id'].unique()
    ids=sorted(ids,key=key)[:2304]
    g=f[f.physical_id.isin(ids)].reset_index(drop=True)
    d=variants['core']
    DATA=g,models,design(g,d['terms'])@d['coefficient']
    with ProcessPoolExecutor(36) as pool:
        y=pd.concat(x for x in pool.map(one,g.groupby('physical_id').indices.values(),chunksize=12) if x is not None)
    save_json(w/'loo.json',clean({k:dict(all=summary(o),rotated=summary(o[o.same==1]) if o.same.sum() else None)
           for k,o in y.groupby('kind') if k in CORE}))
    print('LOO',len(y),flush=True)
    del f,data
    p=b/'v2.9/private_pilot.parquet'
    assert digest(p)==read_summary(b/'v2.9/pilot.json')['sha']
    f=pd.read_parquet(p,filters=[('role','in',['dev','transfer'])])
    with duckdb.connect(str(b/'v2.9/adopted/v2.8/adoption/amendments.duckdb'),read_only=True) as db:
        ids=db.sql('SELECT previous_id FROM aliases').fetchnumpy()['previous_id']
    f=support(colour(f[~f.physical_id.isin(ids)].copy())).reset_index(drop=True)
    print('development',len(f),flush=True)
    r=pilot.evaluate(f,models,variants,58,design=design)
    assert r.discrepancy.max()<1.e-4
    r['zone']=locate(r.ra.to_numpy(),r.dec.to_numpy(),*read_scope(b))
    r=r[r.zone==3]
    r.to_parquet(w/'private_development.parquet')
    q=r[r['sample']=='QSO']
    labels=['base','core','combined']
    out=dict(field=[pilot.score(q,k) for k in labels],trend=trends(q,labels),transfer=stars(b,r),
        signature=digest(w/'private_development.parquet'),reference=h)
    print('development field',out['field'],out['trend'],flush=True)
    save_json(w/'development.json',clean(out))

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
