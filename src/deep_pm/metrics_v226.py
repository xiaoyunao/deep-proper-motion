"""Conditional descriptive scores separate from sky-block inference."""
import numpy as np
import pandas as pd
def centres(x):
    return np.median(x,axis=0)
def norm(x):return np.linalg.norm(x,axis=1)
def ci(x):
    return np.quantile(x,[.025,.975],axis=0)
def cov2(x,y,z):
    return np.asarray([x,z,z,y]).T.reshape(-1,2,2)
def stat(x,V=None):
    v=np.asarray(x,float)
    ok=np.isfinite(v).all(axis=1)
    v=v[ok]
    n=len(v)
    if n<3:return dict(n=n)
    m=centres(v);r=norm(v)
    a=dict(n=n,median=m,mean=v.mean(0),nmad=1.4826*centres(abs(v-m)),p68=np.percentile(r,68),
       p95=np.percentile(r,95),centered=np.percentile(norm(v-m),68),over20=np.mean(r>20),count20=int(sum(r>20)))
    if V is not None:
        V=np.asarray(V)[ok]
        good=np.isfinite(V).all(axis=(1,2))&(np.linalg.det(V)>0)
        if good.any():
            V=V[good];v=v[good]
            sd=np.sqrt(np.diagonal(V,axis1=1,axis2=2))
            z=v/sd
            l=np.einsum('ni,nij,nj->n',v,np.linalg.inv(V),v)
            a.update(ncov=len(z),sigma=centres(sd),cov1=(abs(z)<=1).mean(0),cov2=(abs(z)<=2).mean(0),
                normed=centres(z),pull=1.4826*centres(abs(z-centres(z))),rho=np.median(V[:,0,1]/sd.prod(1)),
                ellipse=[np.mean(l<=-2*np.log(alpha)) for alpha in (.32,.05)],five=np.mean(l>25))
    return a
def quant(x,w,q=.5):
    i=np.argsort(x,kind='stable')
    total=np.cumsum(np.asarray(w)[i])
    if total[-1]<=0:return np.nan
    return np.asarray(x)[i[np.searchsorted(total,total[-1]*q)]]
def med(x,w):
    return np.array([quant(y,w) for y in np.asarray(x).T])
def spatial_blocks(g,seed=226,rep=1000):
    keys=np.sort(g.coarse.unique())
    return pd.Index(keys),np.random.default_rng(seed).multinomial(len(keys),np.ones(len(keys))/len(keys),rep)
def bootquant(x,code,bag,w=None,p=.5):
    idx=np.argsort(x,kind='stable')
    w=np.ones(len(x)) if w is None else np.asarray(w)
    xs=np.asarray(x)[idx]
    a=np.asarray(code)[idx]
    out=[]
    for chunk in np.array_split(bag,max(1,len(bag)//32)):
        tot=np.cumsum(chunk[:,a]*w[idx],axis=1)
        pick=(tot>=tot[:,[-1]]*p).argmax(1)
        out.extend(np.where(tot[:,-1]>0,xs[pick],np.nan))
    return np.asarray(out)
