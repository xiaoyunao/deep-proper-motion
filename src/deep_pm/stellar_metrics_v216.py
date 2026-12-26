"""Paired v2.16 scorecard on frozen and supported targets. Residuals supplied by caller."""
from concurrent.futures import ThreadPoolExecutor
import os
import numpy as np
import pandas as pd
from .unified_model_v212 import clean

GROUPS=('origin','early','late')
PAIRS=('JL','GH','GA','JH','JG','LG')
NREP=240
SEED=216
STATS=['dabs_e','dabs_n','dP68_pct','dtail_pp','d1dev_e_pp','d1dev_n_pp','abs_e','abs_n']
LIMIT=np.array([.3,.3,3.,.5,3.,3.,.3,.3])
NAMES=['med_e','med_n','p68','tail','c1_e','c1_n','c95_e','c95_n']


def change(x,pairs):
    """Bootstrap axis, method axis, statistic axis. Always right minus left."""
    a,b=pairs.T
    zero=abs(x[:,:,:2])
    delta=zero[:,b]-zero[:,a]
    cdev=abs(x[:,:,4:6]-.6827)
    v=x[:,a,2]
    ratio=np.divide(x[:,b,2],v,out=np.full_like(v,np.nan),where=v>0)
    return np.concatenate([delta,100*(ratio-1)[:,:,None],
              100*(x[:,b,3]-x[:,a,3])[:,:,None],100*(cdev[:,b]-cdev[:,a]),zero[:,b]],axis=2)


def weighted_quantile(y,groups,weights,q):
    """Exact np.quantile(linear) for each integer frequency draw without sorting repeats."""
    order=np.argsort(y)
    ys=y[order]
    gs=groups[order]
    out=np.empty(len(weights))
    step=max(1,1_000_000//len(ys))
    for i in range(0,len(weights),step):
        ranks=np.cumsum(weights[i:i+step,gs],axis=1,dtype=np.int64)
        t=q*(ranks[:,-1]-1)
        lo=np.floor(t)
        # Draws include entire groups; every draw has at least one observation.
        idx=(ranks<=lo[:,None].astype(np.int64)).sum(1)
        jdx=(ranks<=np.ceil(t)[:,None].astype(np.int64)).sum(1)
        out[i:i+step]=ys[idx]+(ys[jdx]-ys[idx])*(t-lo)
    return out


def sample_stats(y,r,valid,hits,labels):
    """Exact paired replacement of each physical cluster, keeping all supported targets."""
    ng=labels.max()+1
    rng=np.random.default_rng(SEED)
    weights=rng.multinomial(ng,np.ones(ng)/ng,size=NREP).astype(np.int32)
    def totals(values):
        den=weights@np.bincount(labels[values],minlength=ng)
        samples=hits[values].reshape(values.sum(),-1)
        num=weights@np.stack([np.bincount(labels[values],weights=w,minlength=ng) for w in samples.T],axis=1)
        return np.divide(num,den[:,None],where=den[:,None]>0,out=np.full_like(num,np.nan)).reshape(NREP,len(r.T),-1)
    s=np.empty((NREP,y.shape[1],8))
    for j in range(y.shape[1]):
        for b in range(2):
            s[:,j,b]=weighted_quantile(y[:,j,b],labels,weights,.5)
        s[:,j,2]=weighted_quantile(r[:,j],labels,weights,.68)
    s[:,:,3]=totals(np.ones(len(y),bool))[:,:,0]
    s[:,:,4:]=totals(valid)[:,:,1:] if valid.any() else np.nan
    return s


def slopes(g,y):
    """Simultaneous colour and magnitude slopes conditional on a shared origin."""
    if 'color' not in g:return dict(n=0)
    x=g[['color','r']].to_numpy(float)
    ok=np.isfinite(x).all(1)
    counts=g.groupby('origin',dropna=False).sid.transform('size').to_numpy()
    ok&=counts>=2
    if ok.sum()<20:return dict(n=ok.sum())
    z=np.column_stack([x[ok],y[ok].reshape(ok.sum(),-1)])
    ids=g.origin.to_numpy()[ok]
    z-=pd.DataFrame(z).groupby(ids,dropna=False).transform('mean').to_numpy()
    out,_,rank,s=np.linalg.lstsq(z[:,:2],z[:,2:],rcond=1e-9)
    return dict(n=ok.sum(),rank=rank,condition=s[0]/s[1] if s[1]>0 else None,
                slope=out.reshape(2,-1,2) if rank==2 else None)


def arrays(g,modes):
    y=g[[m+b for m in modes for b in 'en']].to_numpy(float).reshape(len(g),len(modes),2)
    e=g[[m+'s'+b for m in modes for b in 'en']].to_numpy(float).reshape(y.shape)
    if g['sample'].iat[0] in ('GPS1+','HLC'):
        ext=g[['error_e','error_n']].to_numpy(float)[:,None,:]
        e=np.where((e>0)&(ext>=0),np.hypot(e,ext),np.nan)
    if not np.isfinite(y).all():raise ValueError("Incomplete paired residuals")
    return y,e


def compact(g,modes,names,ix,boot=False):
    out={'n':len(g)}
    if not len(g):return out
    labels={}
    eff={}
    for k in GROUPS:
        l,_=pd.factorize(g[k])
        out[k]=len(np.unique(l[l>=0]))
        if (l<0).any():continue
        n=np.bincount(l).astype(float)
        eff[k]=n.sum()**2/(n@n)
        if out[k]>=5:labels[k]=l
    out['effective']=eff
    if len(g)<10:return out
    y,e=arrays(g,modes)
    r=np.linalg.norm(y,axis=2)
    valid=np.isfinite(e).all((1,2))&(e>0).all((1,2))
    out['n_error']=int(valid.sum())
    hits=np.concatenate([(r>20)[:,:,None],abs(y)<=e,abs(y)<=1.95996398454*e],axis=2)
    p=np.empty((len(modes),8))
    p[:,:2]=np.median(y,axis=0)
    p[:,2]=np.percentile(r,68,axis=0)
    p[:,3]=hits[:,:,0].mean(0)
    p[:,4:]=hits[valid,:,1:].mean(0) if valid.any() else np.nan
    s=1.4826*np.median(np.abs(y-p[None,:,:2]),axis=0)
    tail=np.percentile(r,95,axis=0)
    for j,m in enumerate(modes):
        out[m]=dict(bias=p[j,:2],nmad=s[j],p68=p[j,2],p95=tail[j],tail=p[j,3],
                    c1=p[j,4:6],c95=p[j,6:8],dist=abs(p[j,4:6]-.6827))
    out['conditional']=slopes(g,y)
    aligned=change(p[None,:,:],ix)[0]
    out['paired']=dict(zip(names,aligned))
    d=y[:,ix[:,1]]-y[:,ix[:,0]]
    out['shift']=dict(zip(names,np.median(d,axis=0)))
    out['shift_radial']=dict(zip(names,np.percentile(np.linalg.norm(d,axis=2),[68,95],axis=0).T))
    if not boot:return out
    spreads=[]
    for k,l in labels.items():
        q=sample_stats(y,r,valid,hits,l)
        t=change(q,ix)
        out['ci_'+k]=dict(zip(names,np.percentile(t,[2.5,97.5],axis=0).transpose(1,0,2)))
        out['level_'+k]=np.percentile(q,[2.5,97.5],axis=0).transpose(1,0,2)
        spreads.append(np.std(t,axis=0,ddof=1))
    if spreads:
        # Approximate 80% power, two-sided .05, scaling independent groups only.
        w=np.array(spreads)
        worst=np.nan_to_num(w,nan=-1.).argmax(axis=0)
        mde=2.8016*w.max(axis=0)
        unknown=(mde<=0)|~np.isfinite(mde)
        mde[unknown]=np.nan
        req=np.ceil(np.maximum(0,(mde/LIMIT)**2-1)*np.array([out[k] for k in labels])[worst])
        out['order']=list(labels)
        out['power']={name:dict(worst=np.where(unknown[j],-1,worst[j]),mde=mde[j],add_groups=req[j])
                      for j,name in enumerate(names)}
        if len(spreads)==3:
            ci=np.array([[out['ci_'+k][name] for k in GROUPS] for name in names])
            # +1 all upper bounds pass, -1 one lower bound already fails, 0 inconclusive.
            flags=np.where((ci[:,:,1,:]<=LIMIT).all(1),1,np.where((ci[:,:,0,:]>LIMIT).any(1),-1,0))
            out['bounds']=dict(zip(names,np.where(unknown,0,flags)))
    return out


def frame_density(g,modes):
    """Shared g/r masks. Density is conditional on complete multi-epoch support."""
    t=g[g.r.between(20.,23.5,inclusive='left')]
    if len(t)<50:return {'n':len(t)}
    y,_=arrays(t,modes)
    mag=t.r.to_numpy(float)
    edges=np.linspace(20.,23.5,71)
    limits=np.linspace(-24.,24.,81)
    H=np.array([np.histogram2d(mag,h,bins=[edges,limits])[0].astype(int)
                for h in y.reshape(len(t),-1).T])
    trends=[]
    for lo in np.arange(20.,23.5,.25):
        s=(mag>=lo)&(mag<lo+.25)
        if s.sum()>=20:trends.append(dict(r=lo+.125,n=s.sum(),pct=np.percentile(y[s],[16,50,84],axis=0)))
    return dict(n=len(t),x=edges,y=limits,h=H.reshape(len(modes),2,len(edges)-1,-1),trend=trends)


def run(df,modes,stage,*,pair_names=PAIRS):
    """Input contains supported targets, residuals include subtraction of external motion."""
    if not df.sid.is_unique:raise ValueError('Physical source identity duplicated')
    modes=''.join(modes)
    names=[s for s in pair_names if all(m in modes for m in s)]
    ix=np.array([[modes.index(m) for m in s] for s in names])
    jobs=[]
    density={}
    for label,g in df.groupby('sample'):
        g=g.sort_values('sid')
        if 'strict' in g:g=g[g.strict]
        if label=='held':
            f=g
            if 'joint' in f:f=f[f.joint]
            if 'span' in f:f=f[f.span.ge(1.)]
            kinds={'multi':f}
        else:
            a=g[g.zone.eq(3)] if 'zone' in g else g
            kinds={'multi':a[a['mode'].eq('joint_multi_epoch')],
                   'joint':a[a['mode'].str.startswith('joint',na=False)],
                   'dual':a[a['mode'].eq('joint_two_epoch')],
                   'nsc':g[g['mode'].eq('nsc_only')]}
        kinds['indep']=kinds['multi'][kinds['multi'].indep.fillna(False).astype(bool)]
        if label in ('QSO','HLC','GPS1+') and 'G' in modes:
            density[label]=frame_density(kinds['multi'],modes)
        for lo in ([0,21,22,23] if label not in ('test','held') else [0]):
            boot=(lo in (21,22) or label in ('test','held'))
            for name,part in kinds.items():
                if lo:part=part[part.r.between(lo,min(lo+1,23.5),inclusive='left')]
                jobs.append((f'{label}_{lo}',name,part,boot and name in ('multi','indep')))
    def job(row):
        k,m,g,boot=row
        return k,m,compact(g,modes,names,ix,boot)
    scores={}
    ncpu=int(os.environ.get('SLURM_CPUS_PER_TASK','4'))
    with ThreadPoolExecutor(max_workers=min(4,max(1,ncpu))) as pool:
        for k,m,z in pool.map(job,jobs):
            scores.setdefault(k,{})[m]=z
    return clean(dict(stage=stage,modes=modes,pairs=names,metrics=scores,density=density,
                      limit=LIMIT,columns=STATS,levels=NAMES,nrep=NREP,seed=SEED))
