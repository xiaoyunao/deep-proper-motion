"""Point-source responses conditional on colour error. No confirmation data used."""
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import pandas as pd
import numpy as np
from .io import digest,save_json,read_summary
from .production_targets_v27 import context
from .chromatic_model_v29 import regress,support,calibration_draws

def bin_r(r):
    return np.searchsorted([19,20,21,22,23],r,side='right')

def posterior(y,V,S,mu):
    K=S@np.linalg.inv(S+V)
    return mu+np.einsum('nij,nj->ni',K,y-mu),S-K@S

def summaries(f):
    a=f.drop_duplicates('physical_id').set_index('physical_id')[['r','obs_ri','obs_gi']]
    a['bin']=bin_r(a.r)
    w=f[['physical_id','var_ri','var_gi','cov_ri_gi']].dropna().groupby('physical_id')
    # Variance of the median, with normal asymptotics only for >2 independent runs.
    n=w.size()
    a=a.join(w.sum().mul(np.where(n>2,np.pi/2,1)/n**2,axis=0))
    return a

def learn(a):
    rows=[]
    for i in range(6):
        s=a[a.obs_ri.between(-1,2.5)&a.obs_gi.between(-1,4)&a.bin.eq(i)].dropna()
        if len(s)<50:continue
        y=s[['obs_ri','obs_gi']].to_numpy()
        vr,vg,c=s[['var_ri','var_gi','cov_ri_gi']].mean()
        obs=np.cov(y.T)
        e,U=np.linalg.eigh(obs-[[vr,c],[c,vg]])
        S=(U*e.clip(.01))@U.T
        rows.append(dict(bin=i,n=len(y),mean=y.mean(0),intrinsic=S,observed=obs,
                         reliability=1-np.array([vr,vg])/obs.diagonal()))
    return rows

def transform(f,rows):
    a=summaries(f)
    a[['ri_hat','gi_hat','p11','p22','p12']]=np.nan
    for row in rows:
        j=a.index[a.bin.eq(row['bin']) & a.var_ri.notna() & a.var_gi.notna()]
        s=a.loc[j]
        V=s[['var_ri','cov_ri_gi','cov_ri_gi','var_gi']].to_numpy().reshape(-1,2,2)
        m,C=posterior(s[['obs_ri','obs_gi']].to_numpy(),V,np.asarray(row['intrinsic']),np.array(row['mean']))
        a.loc[j,['ri_hat','gi_hat','p11','p22','p12']]=np.c_[m,C[:,0,0],C[:,1,1],C[:,0,1]]
    g=f.join(a[['ri_hat','gi_hat','p11','p22','p12']],on='physical_id')
    g['supported'] &= np.isfinite(g.gi_hat+g.ri_hat)
    g['dc']=np.where(g.survey.eq('SDSS'),g.ri_hat-.3,g.gi_hat-.7)
    mag=g.magnitude.where(g.magnitude.between(10,35)&g.magnitude_error.between(0,1))
    g['db']=(mag-mag.groupby([g.physical_id,g.kind]).transform('median')).fillna(0).clip(-1,1)
    return g

def overlap(f):
    s=f[f.survey.eq('NSC') & f.band.isin(['g','i']) & f.magnitude.between(10,35) & f.magnitude_error.between(0,.3)]
    m=s.groupby(['physical_id','band']).magnitude.median().unstack()
    return pd.DataFrame({'x':m.g-m.i}).join(f.drop_duplicates('physical_id').set_index('physical_id')[['obs_gi','obs_ri']])

def fit(variant):
    f,models,w,kinds=SHARED
    result,data=regress(f,kinds,variant)
    print(variant,result['rank'],result['dimensions'],flush=True)
    ref,noise=calibration_draws(*data,models)
    sd=np.array([dict(g=40,r=20,i=10,z=6,Y=5,u=15,VR=20)[k.split('/')[1]] if t=='dcr' else 5.
                 for k,t in result['terms']])
    v=result['cov']
    pull=sd**2/(sd**2+np.diag(v))
    result.update(undamped=result['coefficient'],prior=sd,pull=pull,
        coefficient=pull*result['coefficient'],reference_shift=ref*pull,noise=noise*pull,
        shrunk_covariance=pull[:,None]*v*pull[None,:],paired_cov=np.cov((ref+noise)*pull,rowvar=False))
    save_json(w/(variant+'.json'),result)
    return digest(w/(variant+'.json'))

def run(b):
    global SHARED
    w=b/'v2.10'
    root=b/'v2.9'
    _,models,h,_=context(b)
    assert h==read_summary(w/'confirmation.json')['reference']
    p=root/'private_pilot.parquet'
    assert digest(p)==read_summary(root/'pilot.json')['sha']
    f=pd.read_parquet(p,filters=[('role','in',['train','dev'])])
    tr=f[f.role.eq('train')&~f.night_test&~f.cell_test].copy()
    law=learn(summaries(tr))
    x=overlap(tr).dropna()
    y=overlap(f[f.role.eq('dev')])
    print('overlap',len(x),len(y),flush=True)
    ab=np.linalg.lstsq(np.c_[np.ones(len(x)),x.x],x[['obs_ri','obs_gi']],rcond=None)[0]
    z=y.dropna()
    err=np.c_[np.ones(len(z)),z.x]@ab-z[['obs_ri','obs_gi']].to_numpy()
    meta=dict(n_train=len(x),n_test=len(z),missing_sdss=int((y.x.notna() & y.obs_gi.isna()).sum()),
       transform=ab,covariance=np.cov(err.T),percentile=np.percentile(err,[16,50,84],axis=0))
    tr=transform(tr,law)
    table=support(tr)
    print(table,flush=True)
    del f
    SHARED=tr,models,w,table.index[table.fit].tolist()
    variants=['fixed','free','combined']
    with ProcessPoolExecutor(max_workers=3) as pool:
        files=dict(zip(variants,pool.map(fit,variants)))
    save_json(w/'models.json',dict(files=files,law=law,colour_proxy=meta,support=table.reset_index().to_dict('records'),
             base=h,code=digest(Path(__file__)),protocol=digest(Path('docs/chromatic_protocol_v210.md'))))

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
