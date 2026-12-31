"""P2c. One PSD moment estimator, no recentering of held fields.
Units: mas/year, covariance in (mas/year)^2. Each field gets one vote.
"""
from hashlib import sha256
import numpy as np
import pandas as pd

DRAWS=2000
SEED=229
TRIPLES=['EE','EN','NN']
PS=[68,95]
def unpack(a,p):
    x=np.asarray(a[[p+k for k in TRIPLES]],float)
    return x[:,[0,1,1,2]].reshape(-1,2,2)
def pack(u,p):
    return {p+k:u[...,i,j] for k,(i,j) in zip(TRIPLES,[(0,0),(0,1),(1,1)])}
def fold(x):
    return int.from_bytes(sha256(('229fold:'+str(int(x))).encode()).digest(),'big')%5
def coverage(r,p):
    return r<=-2*np.log1p(-p*.01)
def raw(x,C):
    sign,d=np.linalg.slogdet(C)
    assert np.all(sign>0) and np.all(C[:,0,0]>0) and np.isfinite(x).all()
    q=np.einsum('ni,nij,nj->n',x,np.linalg.inv(C),x)
    out=dict(D=np.sqrt(q),nll=(q+d+2*np.log(2*np.pi))/2)
    for p in PS:
        out['inside'+str(p)]=coverage(q,p).astype(int)
        out['area'+str(p)]=np.pi*np.exp(d/2)*(-2*np.log1p(-p*.01))
    return out
def metrics(x,C):
    met=raw(x,C)
    med=np.median(x,axis=0)
    err=C.diagonal(axis1=1,axis2=2)**.5
    z=x/err
    zz=np.median(z,axis=0)
    r=np.linalg.norm(x,axis=1)
    dc=np.linalg.norm(x-med,axis=1)
    s=dict(n=len(x),rms=np.mean(r**2)**.5,nll=met['nll'].mean(),
           **pack(C.mean(0),'vmean'),**pack(np.cov(x.T),'emp'))
    for i,k in enumerate(['E','N']):
        s.update({k+'_mean':x[:,i].mean(),k+'_med':med[i],k+'_nmad':1.4826*np.median(abs(x[:,i]-med[i])),
                  k+'_medSE':np.median(err[:,i]),k+'_zmed':zz[i],k+'_znmad':1.4826*np.median(abs(z[:,i]-zz[i])),
                  k+'_1sig':int((abs(z[:,i])<=1).sum()), k+'_2sig':int((abs(z[:,i])<=2).sum())})
    for p in PS:
        s['p'+str(p)],s['dc'+str(p)],s['D'+str(p)]=np.percentile(np.stack([r,dc,met['D']]),p,axis=1)
        s['inside'+str(p)]=int(met['inside'+str(p)].sum())
        s['meanArea'+str(p)]=met['area'+str(p)].mean()
    s['over5']=int((met['D']>5).sum())
    return s
def byblock(field):
    u,i,n=np.unique(field,return_inverse=True,return_counts=True)
    q=n/n.sum()
    return dict(blocks=len(n),eff=1./np.dot(q,q),peak=q.max()),i,n
def bootstrap(field,m):
    # Whole HEALPix blocks in the held sample; intervals condition on fold estimates.
    info,i,n=byblock(field)
    bag=np.random.default_rng(SEED).multinomial(len(n),np.ones(len(n))/len(n),DRAWS)
    point=m.mean(0)
    bs=bag@np.stack([np.bincount(i,weights=x) for x in m.T],axis=1)/(bag@n)[:,None]
    return info,point,bs
def terms(u,V):
    # additive sufficient statistics for the training-fold moments
    return np.column_stack((np.ones(len(u)),u,u[:,0]**2,u[:,0]*u[:,1],u[:,1]**2,V[:,0,0],V[:,0,1],V[:,1,1]))
def estimator(a):
    n=a[:,0,None]
    avg=a[:,1:3]/n
    sub=avg[:,[0,0,1]]*avg[:,[0,1,1]]
    q=(a[:,3:6]-sub*n)/np.maximum(n-1,1)-a[:,6:9]/n
    w,v=np.linalg.eigh(q[:,[0,1,1,2]].reshape(-1,2,2))
    return (v*np.maximum(w,0)[:,None,:])@v.transpose(0,2,1),w
def fit(u,V,b,doCI):
    d=terms(u,V)
    info,idx,n=byblock(b)
    S,w=estimator(d.sum(axis=0,keepdims=True))
    o=dict(**info,fields=len(u),rawMin=w[0,0],rawMax=w[0,1],**pack(S[0],'S'),
           centerE=u[:,0].mean(),centerN=u[:,1].mean())
    if doCI:
        bag=np.random.default_rng(SEED).multinomial(len(n),np.ones(len(n))/len(n),DRAWS)
        ss=bag@np.stack([np.bincount(idx,weights=y) for y in d.T],axis=1)
        sims,_=estimator(ss)
        for name,vec in pack(sims,'S').items():
            o[name+'_lo'],o[name+'_hi']=np.quantile(vec,[.025,.975])
    return S[0],o
def training(rows,t,f,k):
    train=t.copy()
    shared={}
    for col in sorted(k):
        if col not in rows:continue
        blocked=set().union(*rows[col].values[f])
        mix=np.asarray([not v.isdisjoint(blocked) for v in rows[col]])
        shared[col+'_coupled']=int((mix&t).sum())
        train&=~mix
    return train,shared
def evaluate(rows,methods):
    import healpy as hp
    rows=rows.reset_index(drop=True)
    x=rows[['E','N']].to_numpy(float)
    b=rows.block.to_numpy(int)
    V=unpack(rows,'V')
    out=[];scores=[];preds=[]
    for method in methods:
        pred=np.full_like(V,np.nan)
        for i in range(5):
            f=rows.fold.eq(i).to_numpy(bool)
            if not f.any():continue
            t=~f
            fullset={'network','early','late','night','first'}
            # Remove the single largest radius only in training as a sensitivity.
            if method=='trim1':
                j=np.flatnonzero(t)
                if len(j):t[j[np.argmax((x[j]**2).sum(axis=1))]]=False
            if method=='buffer':
                nb=hp.get_all_neighbours(8,np.unique(b[f]),nest=False).ravel()
                t&=~np.isin(b,nb)
            guards={'firstRun':{'first'},'allVisits':{'early','late','night'},'network':{'network'},
                    'allRuns':{'early'},'allExposures':{'late'},'allNights':{'night'}}
            q,coupling=training(rows,t,f,fullset if method=='primary' else guards.get(method,set()))
            if method in guards:t=q
            row=dict(method=method,fold=i,held=int(f.sum()),train=int(t.sum()),
                     trainBlocks=int(np.unique(b[t]).size),**coupling)
            if row['train']<30 or row['trainBlocks']<10:
                out.append(dict(row,status='lowSupport'))
                continue
            A,s=fit(x[t],V[t],b[t],method=='primary')
            out.append(dict(row,status='eligible',**s))
            pred[f]=A
        ok=np.isfinite(pred).all((1,2))
        if not ok.any():continue
        a=rows[ok].copy()
        m0=raw(x[ok],V[ok])
        m1=raw(x[ok],V[ok]+pred[ok])
        if method=='primary':
            w=a[['field','block','fold','n']].copy()
            for tag,group in [('base_',m0),('plus_',m1),('',pack(pred[ok],'S'))]:
                for name,vec in group.items():w[tag+name]=vec
            preds.append(w)
        v=dict(delta=m1['nll']-m0['nll'])
        for tag,z in [('base_',m0),('plus_',m1)]:
            for name,y in z.items():v[tag+name]=y
        matrix=np.stack(list(v.values()),axis=1)
        groups={'all':np.ones(len(a),bool)}
        if method=='primary':
            one=a['singleFrac'].to_numpy(float)>=.5
            groups.update(majoritySingle=one,majorityMulti=~one,atLeast100=(a.n>=100).values,
                          under100=(a.n<100).values)
        for sub,g in groups.items():
            if np.count_nonzero(g)<5:continue
            base=a.block.to_numpy()[g]
            infos,values,drawn=bootstrap(base,matrix[g])
            row=dict(method=method,subset=sub,fields=int(g.sum()),paired_complete=bool(ok.all()),**infos)
            for j,name in enumerate(v):
                row[name]=values[j]
                row[name+'_lo'],row[name+'_hi']=np.quantile(drawn[:,j],[.025,.975])
                if 'inside' in name:row[name+'_num']=int(v[name][g].sum())
            for p in PS:
                s='inside'+str(p)
                y=p*.01
                row['pass'+str(p)]=int(abs(row['plus_'+s]-y)<abs(row['base_'+s]-y) or
                                     row['plus_'+s+'_lo']<=y<=row['plus_'+s+'_hi'])
            if row['blocks']>1:
                _,idx,cnt=byblock(base)
                deleted=(sum(v['delta'][g])-np.bincount(idx,weights=v['delta'][g]))/(g.sum()-cnt)
                row['omitBlock_min']=deleted.min();row['omitBlock_max']=deleted.max()
            row['scorePass']=int(row['delta_hi']<0)
            row['meets']=int(row['scorePass'] and row['pass68'] and row['pass95'] and
                             row['paired_complete'] and row['blocks']>=10)
            scores.append(row)
    return out,scores,preds
