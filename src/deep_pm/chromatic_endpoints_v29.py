"""Fixed, paired dark-QSO endpoints. No candidate choice or reordering by final score."""
from concurrent.futures import ProcessPoolExecutor
import os
from pathlib import Path
import numpy as np
import pandas as pd
from .chromatic_pilot_v29 import strata,pm_summary
from .io import digest,read_summary,save_json

def quantile(x,w,q=.5):
    j=x.argsort()
    u=w[j].cumsum()
    return x[j[np.searchsorted(u,q*u[-1])]]

def stats(x,w):
    m=np.array([quantile(z,w) for z in x.T])
    scale=np.array([quantile(z,w) for z in abs(x-m).T])*1.4826
    v=np.linalg.norm(x,axis=1)
    return np.r_[abs(m),scale,quantile(v,w,.68),np.average(v>20,weights=w)]

def delta(a,b,w):
    x,y=stats(a,w),stats(b,w)
    d=y-x
    d[2:5]/=x[2:5]
    return d

def field(z,w,cells):
    med=np.array([[quantile(col[i],w[i]) for col in z.T] for i in cells])
    return np.sqrt(np.mean(np.sum(med**2,axis=1))),med

def resample(arg):
    seed,blocks,n=arg
    a,b,cells,mask,ids=SHARED
    group=ids[blocks]
    rng=np.random.default_rng(seed)
    values=[]
    for _ in range(n):
        w=rng.exponential(1,group.max()+1)[group]
        old,mo=field(a,w,cells)
        new,mn=field(b,w,cells)
        values.append((np.concatenate([np.atleast_1d(new-old)]+[delta(a[i],b[i],w[i]) for i in mask]),np.stack([mo,mn])))
    return values

def endpoint(f,label,workers,draws=499):
    global SHARED
    f=f.reset_index(drop=True)
    sel=strata(f)
    cells=[g.index.to_numpy() for _,g in sel.groupby('stratum')]
    a=f[['basee','basen']].to_numpy()
    b=f[[label+'e',label+'n']].to_numpy()
    assert np.isfinite(a+b).all()
    categories={}
    primary=[]
    for lo,hi in [(21,22),(22,23),(23,23.5)]:
        s=f.loc[(f.refmag>=lo)&(f.refmag<hi)]
        if not len(s):
            continue
        idx=s.index.to_numpy()
        if lo<23:
            primary.append(idx)
        categories[str(lo)]=dict(matched=len(s),supported=int(s.ok.sum()),base=pm_summary(a[idx]),candidate=pm_summary(b[idx]),
                      runs=s.run.nunique(),nights=s.night.nunique(),sky=s.cell.nunique(),
                      field_cells=sel.loc[sel.index.isin(idx)].cell.nunique())
    d=dict(by_mag=categories,strata=len(cells),field_n=len(sel))
    if len(primary)<2 or not cells or any(min(categories[k]['runs'],categories[k]['nights'])<20 or
                  categories[k]['field_cells']<12 for k in ['21','22']):
        return dict(**d,passed=False,reason='insufficient independent support')
    unit=np.ones(len(f))
    old,new=field(a,unit,cells)[0],field(b,unit,cells)[0]
    # Unknown site on a dominant exposure cannot define a local night.
    # Keep every object, give missing labels a single common multiplier
    # per blocking scheme. They never increase the observed support count.
    d['unlabelled_block']={k:int(f[k].isna().sum()) for k in ('run','night')}
    ids={k:pd.factorize(f[k])[0] for k in ['run','night','cell','physical_id']}
    for k in d['unlabelled_block']:
        idx=ids[k]
        idx[idx<0]=idx.max()+1
    SHARED=a,b,cells,primary,ids
    assert all(np.min(v)>=0 for v in ids.values())
    schemes=list(ids)
    tasks=[(292000+100*s+j,kind,min(10,draws-j*10)) for s,kind in enumerate(schemes) for j in range((draws+9)//10)]
    results={k:[] for k in schemes}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for task,rows in zip(tasks,pool.map(resample,tasks)):
            results[task[1]].extend(rows)
    bounds={k:np.percentile([r[0] for r in rows],97.5,axis=0) for k,rows in results.items()}
    sampling=np.var([r[1] for r in results['physical_id']],axis=0,ddof=1).sum(-1).mean(-1)
    upper=np.max([bounds[k] for k in ['run','night','cell']],axis=0)
    limits=np.tile([.10,.10,.05,.05,.05,.002],2)
    return dict(**d,field=[old,new],change=new-old,upper=upper,by_scheme=bounds,draws=draws,
            median_noise_squared=sampling,noise_adjusted_amplitude=np.sqrt(np.maximum(0,np.square([old,new])-sampling)),
            order='field, then 21 and 22 bins each abs median east/north, relative NMAD east/north and P68, absolute >20 fraction',
            passed=bool(new-old<=-.1 and upper[0]<0 and np.all(upper[1:]<=limits)))

def run(b):
    root=b/'v2.9'
    rec=read_summary(root/'paired.json')
    path=root/'private_final.parquet'
    assert digest(path)==rec['sha'] and rec['selection']==digest(root/'selection.json')
    choice=read_summary(root/'selection.json')['choice']
    f=pd.read_parquet(path)
    q=f.loc[f['sample']=='QSO'].copy()
    assert q.role.eq('final').all() and q.physical_id.is_unique
    q=q.loc[q.refmag.ge(21)&q.refmag.lt(23.5)]
    d=endpoint(q,choice,40)
    d['selection']=rec['selection']
    d['linear_error_p50_p95']=np.percentile(q[choice+'_linear_error'],[50,95])
    d['draw_se_24_48_p50_p95']=np.percentile(q.draw_change,[50,95])
    save_json(root/'pm_endpoint.json',d)
    print('final',choice,d.get('field'),d.get('upper'),d['passed'],flush=True)

if __name__=='__main__':
    assert os.environ.get('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
