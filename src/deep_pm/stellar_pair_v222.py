"""Late relative network and the early/late step on one shared physical graph."""
from .stellar_work_v221 import *
from . import stellar_work_v221 as base
from .stellar_pair_v220 import gls
from scipy.linalg import null_space
import time,resource
D=B/'v2.22'
HH=['Hgal','Hfree','HGaia']
ORDER=FOUR+HH

def cross(G,t):
    A=np.zeros((len(G),2))
    A[:len(t)]=np.c_[np.ones(len(t)),t]
    R=A.T@G@A
    condition=np.linalg.cond(R)
    if not condition<1e9:raise ValueError('cross')
    return A,np.linalg.solve(R,A.T),condition

def modes(g,center):
    a=g.groupby('sid')[['ra_deg','dec_deg']].transform('mean').to_numpy()
    return np.c_[np.ones(len(a)),(a[:,0]-center[0]+180)%360-180,a[:,1]-center[1]]

def change(g,center):
    p=native(g)
    return (5*(years(g.observation_time)-2015.5)[:,None,None,None]*p[:,:,:,None]*modes(g,center)[:,None,None,:]).reshape(len(g),2,6)

def inputs(g,k,early):
    y,n,p=dict(layers(g,k,{},['J']))['J']
    j=native(g)
    if early.any():
        z,w=grid.lookup(g[early],k)
        y[early]-=(j[early]@z[...,None])[...,0]
        n[early]+=w@j[early].transpose(0,2,1)
    ids=pd.factorize(g.sid)[0]
    rng=np.random.default_rng(222+int(key(str(g.physical_id.iat[0]))[:7],16))
    w=np.sqrt(2500+g[['sigma_east_mas','sigma_north_mas']].to_numpy()**2)
    w=(rng.normal(size=n.shape)*w[:,None,:])@j.transpose(0,2,1)
    ph=np.stack([kernels.phot_noise(g.sid.to_numpy(),q) for q in ('gi','r')])
    x=np.concatenate([y[:,None,:],w-n-np.einsum('nip,pnd->ndi',p,ph)],axis=1)
    if early.any():
        x[:,0]-=x[np.unique(ids,return_index=True)[1][ids],0]
        return x
    gp=(j@g[old.GP].to_numpy().reshape(-1,2,5))@rng.normal(size=(ids.max()+1,5,48))[ids]
    truth=np.concatenate([g[['dxe','dxn']].to_numpy()[:,None,:],gp.transpose(0,2,1)],axis=1)
    return x,truth

def solve(g,k,names,center):
    n=len(names)
    if not 3<=n<=550:raise ValueError('size')
    late=g[g.group.isin(names)]
    star=late[late.role.eq('anchor')]
    r=late[late.role.eq('ref')]
    t=years(late.groupby('group').observation_time.mean().loc[names]);t-=t.mean()
    if np.ptp(t)<1:raise ValueError('span')
    e=g[g.kind.eq('APO/r')&g.role.eq('ref')&g.sid.isin(r.sid)]
    keys=grid.LOOKUP[k][0]
    ok=np.ones(len(e),bool)
    for q,_ in grid.corners(e.ra_deg.to_numpy(),e.dec_deg.to_numpy(),e.gi0.to_numpy(int)):
        ok&=keys[np.searchsorted(keys,q).clip(max=len(keys)-1)]==q
    early=e[ok]
    if early.sid.nunique()<5:raise ValueError('early')
    labels=names.append(pd.Index(early.group.unique()))
    f=pd.concat([r,early],ignore_index=True)
    G,gr,gw,ge=system(f,labels,'galaxy')
    S,sr,sw,se=system(star,names,'free')
    R,rr,rw,re=system(r,names,'galaxy')
    if np.linalg.matrix_rank(R,tol=max(np.diag(R))*1e-9)!=n-1:raise ValueError('galrank')
    P,_,cond=projectors(S,R,t)
    Q=projectors(R,R,t)[0]
    A,L,h=cross(G,t)
    U=A[:n];F=np.eye(n)-U@L@G[:,:n]
    ref=inputs(f,k,np.arange(len(f))>=len(r))
    data,truth=inputs(star,k,np.zeros(len(star),bool))
    b=gr(ref)
    vv=change(star,center)
    Y=np.concatenate([(data-truth).transpose(0,2,1),vv],axis=2)
    Z=gls(star,names,t,Y)
    rel=[Q@rr(ref[:len(r)]),P@sr(data),Z[:,:,:49].transpose(0,2,1).reshape(n,-1)]
    solutions=[];steps=[]
    for v in rel:
        beta=(L@(b-G[:,:n]@v)).reshape(2,49,2)
        steps.append(dict(value=beta[:,0],cov=np.cov(beta[:,1:].transpose(0,2,1).reshape(4,48))))
        solutions.append(v.reshape(n,49,2)+np.einsum('ij,jka->ika',U,beta))
    inj=np.stack([np.zeros((n,2,6)),(F@P@sr(vv)).reshape(n,2,6),np.zeros((n,2,6)),(F@Z[:,:,49:].reshape(n,-1)).reshape(n,2,6)])
    sig=np.c_[np.zeros(n),U,np.arange(n)==n//2]
    test=np.vstack([sig,np.zeros((len(G)-n,4))])
    test[:,0]=1
    check=F@P@sr(se@sig)+U@L@gr(ge@test)
    fd=[]
    for M,fun,x in [(F@P,sr,data),(F@Q,rr,ref[:len(r)]),(U@L,gr,ref)]:
        a=x[:,0].copy()
        if len(a)==len(star) and fun is sr:a-=truth[:,0]
        for d in [.001,.002]:
            fd.append(np.max(abs(M@((fun(a+d*x[:,1])-fun(a-d*x[:,1]))/(2*d)-fun(x[:,1])))))
    def ne(E,w):return np.percentile((E.T@w)**2/(E.T@(w*w)),[0,50,100])
    err=np.max(abs(check-sig),0)
    audit=dict(groups=n,rank=n-2,span=np.ptp(t),cond=[cond,h],before=e.sid.nunique(),cross=early.sid.nunique(),
        stars=star.sid.nunique(),ref=r.sid.nunique(),effStar=ne(se,sw),effGal=ne(re,rw),maxlev=max(t*t/(t@t)),
        steps=steps,fd=fd,constant_step_drift_jump=err,curve=np.std(F@P@sr(truth[:,0]),axis=0),
        injection_max=abs(inj).max(axis=(1,2)),gauge=max(abs(U.T@v).max() for v in rel))
    assert np.isfinite(solutions).all()
    return (names,solutions,inj),audit

def network(g,k):
    center=tuple(g[['ra_deg','dec_deg']].median())
    c=peel(g[~g.kind.eq('APO/r')])
    result=[];audit=[];fail={}
    queue=[c] if len(c) else []
    while queue:
        c=queue.pop()
        names=pd.Index(sorted(c.group.unique()))
        v=c[c.role.eq('anchor')]
        E=sp.csr_matrix((np.ones(len(v)),(pd.factorize(v.sid)[0],names.get_indexer(v.group))))
        count,lab=sp.csgraph.connected_components(E.T@E)
        if count>1:
            for j in range(count):
                a=peel(c[c.group.isin(names[lab==j])])
                if len(a):queue.append(a)
            continue
        sub=g[g.kind.eq('APO/r')|g.index.isin(c.index)]
        try:z,q=solve(sub,k,names,center)
        except ValueError as exc:
            if str(exc) not in ['size','span','early','rank','cross','galrank']:raise
            fail[str(exc)]=fail.get(str(exc),0)+len(names)
            continue
        result.append(z);audit.append(q)
    return (center,result),dict(accepted=audit,fail=fail,initial=[g[g.role==a].sid.nunique() for a in ['ref','anchor']])
