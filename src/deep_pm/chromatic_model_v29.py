"""Joint relative colour, magnitude and geometric response in native sky axes."""
import numpy as np
import pandas as pd
from .chromatic_visits_v29 import key

def features(f):
    f=f.copy()
    early=f.survey.eq('SDSS')
    source=f.groupby('physical_id',sort=False)
    for col in ('ri','gi'):
        f['obs_'+col]=source[col].transform('median')
    f['dc']=np.where(early,f.obs_ri-.3,f.obs_gi-.7)
    f['dm']=f.r-21
    f['sd']=np.sin(np.deg2rad(f.dec_deg))
    f['supported']=f.obs_ri.between(-1,2.5)&f.obs_gi.between(-1,4)&f.sec_z.between(1,5)&np.isfinite(f.dm)
    for var in ('night','cell'):
        f[var+'_test']=f[var].map({x:key(x)%5==0 for x in f[var].unique()})
    return f

def support(f):
    table=f.loc[f.supported].groupby('kind').agg(sources=('physical_id','nunique'),groups=('group','nunique'),
                   nights=('night','nunique'),visits=('kind','size'),z_std=('sec_z','std'))
    table['fit']=(table.sources>=100)&(table.groups>=10)&(table.nights>=5)
    return table

def names(kinds,variant):
    terms=[]
    for k in sorted(kinds):
        if variant in ('fixed','combined','free'):
            if k!='APO/r' or variant=='free':
                terms.append((k,'dcr'))
            if variant=='combined':
                if k!='APO/r':
                    terms.extend((k,t) for t in ['ce','cn','me','mn'])
                terms.extend((k,t) for t in ['be','bn'])
        if variant in ('dcr','joint','space'):
            terms.append((k,'dcr'))
        if k!='APO/r' and variant in ('static','joint','space'):
            terms.extend((k,t) for t in ['ce','cn','me','mn'])
            if variant=='space':
                terms.extend((k,t) for t in ['se','sn'])
    return terms

def design(f,terms):
    a=np.zeros((len(f),2,len(terms)))
    kinds=f.kind.to_numpy()
    for j,(kind,t) in enumerate(terms):
        ok=(kinds==kind)&f.supported.to_numpy()
        if t=='dcr':
            a[ok,:,j]=f.loc[ok,['ze','zn']].to_numpy()*f.dc.to_numpy()[ok,None]
        else:
            v=f.db if t[0]=='b' else f.dm if t[0]=='m' else f.dc*f.sd if t[0]=='s' else f.dc
            a[ok,int(t[1]=='n'),j]=v.to_numpy()[ok]
    return a

def residualize(z,weights,codes,tol=1.e-6,limit=800):
    """Schur-complement weighted projections; both axes in one matrix."""
    from scipy.sparse import csr_matrix
    u=np.array(z,dtype=float,order='C',copy=True)
    if len(codes)==2:
        # Iterate only on the sparse source/group graph. Repeatedly materializing
        # the dense visit design for every projection dominates full-sample cost.
        a,b=codes
        ab=csr_matrix((weights,(a,b)))
        ba=ab.T.tocsr()
        ia=1/np.bincount(a,weights).clip(1.e-20)
        ib=1/np.bincount(b,weights).clip(1.e-20)
        left=csr_matrix((weights,(a,np.arange(len(a)))))@u
        right=csr_matrix((weights,(b,np.arange(len(b)))))@u
        # Solve singular normal equations on the range of the normalized
        # group Laplacian. The right hand side has zero component sum.
        root=np.sqrt(ib)[:,None]
        res=root*(right-ba@(ia[:,None]*left))
        v=np.zeros_like(res)
        direction=res.copy()
        norm=(res*res).sum(0)
        for _ in range(limit):
            error=np.max(np.abs(root*res),axis=0)
            largest=error.max()
            if largest<tol:
                break
            action=direction-root*(ba@(ia[:,None]*(ab@(root*direction))))
            denom=(direction*action).sum(0)
            step=np.divide(norm,denom,out=np.zeros_like(norm),where=(denom>1.e-28)&(error>=tol))
            v+=direction*step
            res-=action*step
            prev=norm
            norm=(res*res).sum(0)
            direction=res+direction*np.divide(norm,prev,out=np.zeros_like(norm),where=prev>0.)
        v*=root
        h=(left-ab@v)*ia[:,None]
        for i in range(0,len(u),20000):
            sl=slice(i,i+20000)
            u[sl]-=h[a[sl]]+v[b[sl]]
    else:
        raise ValueError("Expected source and group codes")
    return u,largest

def regress(f,kinds,variant,within_band=False):
    f=f.loc[f.supported & f.kind.isin(kinds)].copy()
    if within_band:
        f['sid']=f.physical_id.astype(str)+'/'+f.kind
        f=f.loc[f.groupby('sid').night.transform('nunique')>1]
    else:
        f['sid']=f.physical_id
    terms=names(kinds,variant)
    x=design(f,terms)
    y=f[['east','north']].to_numpy()
    base=1/(2500.+(f.sigma_east_mas.to_numpy()**2+f.sigma_north_mas.to_numpy()**2)/2)
    base=base/base.mean()
    n=len(terms)
    codes=[pd.factorize(f[c])[0] for c in ['sid','group']]
    raw=np.concatenate([y[:,:,None],x],axis=2).reshape(len(f),-1)
    w=base
    for iteration in range(3):
        clean,diff=residualize(raw,w,codes)
        clean=clean.reshape(-1,n+1)
        X=clean[:,1:]
        Y=clean[:,0]
        ww=np.repeat(w,2)
        norm=X.T@(ww[:,None]*X)
        inv=np.linalg.pinv(norm,rcond=1.e-10)
        coef=inv@(X.T@(ww*Y))
        res=Y-X@coef
        if iteration<2:
            w=base*np.minimum(1.,2.5/np.maximum(1e-8,np.linalg.norm(res.reshape(-1,2),axis=1)*np.sqrt(base)/80.))
    rank=int(np.linalg.matrix_rank(norm,tol=np.max(np.linalg.eigvalsh(norm))*1.e-10))
    score=(X*(ww*res)[:,None]).reshape(-1,2,n).sum(axis=1)
    labels=pd.factorize(f.night)[0]
    grouped=np.zeros((labels.max()+1,n))
    np.add.at(grouped,labels,score)
    cov=inv@grouped.T@grouped@inv
    return dict(variant=variant,terms=terms,coefficient=coef,cov=cov,rank=rank,dimensions=n,
                singular=np.linalg.svd(norm,compute_uv=False),visits=len(f),groups=f.group.nunique(),
                sources=f.physical_id.nunique(),nights=len(grouped),projection_step=diff), (f,X,ww,inv,grouped)

def calibration_draws(f,X,ww,inv,grouped,models):
    """Frozen-weight linearisation with the actual paired reference realizations."""
    from .coordinate_metric import forward_jacobian
    ref=np.empty((len(f),2,48))
    for k,i in f.groupby('component').indices.items():
        m=models[k]
        j=forward_jacobian(f.ra_deg.to_numpy()[i],f.dec_deg.to_numpy()[i],m[0])
        modes=m[3][f.gi0.to_numpy()[i]]
        ref[i]=-np.linalg.solve(j,modes.transpose(0,2,1))
    # X is already projected, so no second nuisance projection is needed.
    shift=(inv@((X.T*ww)@ref.reshape(-1,48))).T
    rng=np.random.default_rng(291212)
    noise=rng.standard_normal((48,len(grouped)))@grouped@inv
    return shift-shift.mean(0),noise-noise.mean(0)

def offset(f,models):
    from .coordinate_metric import forward_jacobian
    f=f.copy()
    center=f.groupby(['component','physical_id'])[['cx','cy']].transform('median')
    xy=f[['cx','cy']].to_numpy()-center.to_numpy()
    val=np.empty_like(xy)
    for k,i in f.groupby('component').indices.items():
        j=forward_jacobian(f.ra_deg.to_numpy()[i],f.dec_deg.to_numpy()[i],models[k][0])
        val[i]=np.linalg.solve(j,xy[i,:,None])[:,:,0]
    f[['east','north']]=val
    return f
