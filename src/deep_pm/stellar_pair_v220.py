"""Unbinned validation galaxies, full Gaia covariance sensitivity, and fixed-weight gauge."""
from .stellar_work_v220 import (D,np,pd,old,sp,years,peel,system,projectors,load,native,
                               save_json,clean,BANDS,grouped)
from .stellar_checks_v220 import apertures,REFSPAN
from . import stellar_stats_v220 as st
from scipy.linalg import null_space
from scipy.spatial import cKDTree

def shared(q,h):
    """Same-origin, equal field, EN at field centre. Delete both ends of incident pairs."""
    rows=[];roles=[];sizes=[]
    for _,(i,xy,R) in st.field(pd.concat([q,h]) if h is not None else q).items():
        p=cKDTree(xy).query_pairs(.50,output_type='ndarray')
        a,b=p.T
        ok=np.linalg.norm(xy[a]-xy[b],axis=1)>=.05
        if h is not None:
            mask=np.isin(i,q.index)
            ok&=mask[a]!=mask[b]
        if not ok.any():continue
        a,b=a[ok],b[ok]
        x=np.einsum('nab,nkb->nka',R,st.X[i,:,:2])
        rows.append(np.mean(x[a]*x[b],0))
        sizes.append(len(a))
        u=st.G.loc[i[np.unique(np.r_[a,b])]]
        roles.append([u[k].unique() for k in st.groups])
    if not rows:return {'fields':0}
    value=np.mean(rows,axis=0)
    def stats(a):return np.stack([a,a-a[0],a-a[st.C.index('local')]])
    env=[]
    for b in range(3):
        keep=np.unique([[v not in t[b] for t in roles] for v in np.unique(np.concatenate([t[b] for t in roles]))],axis=0)
        if len(keep)<5 or keep.sum(1).min()<2:break
        env.append(st.delete_center(stats(value),[stats(np.mean(np.array(rows)[s],axis=0)) for s in keep]))
    return dict(fields=len(rows),pairs=sum(sizes),axes=value,ci=st.env(env) if len(env)==3 else None)

def gls(star,names,t,Y):
    # Whitened five-parameter uncertainties are marginalized, never made independent per visit.
    ids=pd.factorize(star.sid)[0]
    groups=names.get_indexer(star.group)
    n=len(star);m=len(names)
    j=native(star)
    v=2500+star[['sigma_east_mas','sigma_north_mas']].to_numpy()**2
    W=sp.block_diag(np.linalg.inv((j*v[:,None,:])@j.transpose(0,2,1)),format='csr')
    U=j@star[old.GP].to_numpy().reshape(n,2,5)
    a=U.transpose(0,2,1)@np.linalg.solve((j*v[:,None,:])@j.transpose(0,2,1),U)
    V=sp.csr_matrix((U.ravel(),(np.repeat(np.arange(n*2),5),(np.repeat(ids,2)[:,None]*5+np.arange(5)).ravel())),shape=(n*2,(ids.max()+1)*5))
    E=sp.eye(2*m,format='csr')[(2*groups[:,None]+np.arange(2)).ravel()]
    K=V.T@W
    A=sp.block_diag(np.linalg.inv(grouped(a,ids)+np.eye(5)),format='csr')
    Z=E.T@W-(K@E).T@A@K
    Q=np.kron(null_space(np.array([np.ones(m),t])),np.eye(2))
    H=Q.T@(Z@E)@Q
    return (Q@np.linalg.solve(H,Q.T@(Z@Y.reshape(n*2,-1)))).reshape(m,2,-1)

def runone(arg):
    k,i=arg;g=F.iloc[i]
    c=peel(g);cases=[];gauge=[]
    if not len(c):return [],[]
    names=pd.Index(sorted(c.group.unique()))
    v=c[c.role.eq('anchor')]
    E=sp.csr_matrix((np.ones(len(v)),(pd.factorize(v.sid)[0],names.get_indexer(v.group))))
    count,lab=sp.csgraph.connected_components(E.T@E)
    m=old.prod.CTX[1][k]
    for u in range(count):
        labels=names[lab==u]
        if not 3<=len(labels)<=550:continue
        x=c[c.group.isin(labels)]
        r=x[x.role.eq('ref')];s=x[x.role.eq('anchor')]
        t=years(x.groupby('group').observation_time.mean().loc[labels]);t-=t.mean()
        G,gr,_,_=system(r,labels,'galaxy')
        S,sr,_,_=system(s,labels,'free')
        A,ar,_,_=system(s,labels,'prior')
        if np.linalg.matrix_rank(G,tol=max(np.diag(G))*1.e-9)!=len(G)-1:continue
        try:P,H,_=projectors(S,G,t);U=projectors(A,G,t)[0]
        except ValueError:continue
        R=np.eye(len(t))-H@G
        Y=s[['jx','jy']].to_numpy()
        truth=s[['dxe','dxn']].to_numpy()
        drift=H@gr(r[['jx','jy']].to_numpy())
        gl=R@gls(s,labels,t,Y-truth)[:,:,0]+drift
        naive=R@U@ar(Y-truth)+drift
        free=R@P@sr(Y)+drift
        curved=R@P@sr(Y-truth)+drift
        data=g[g.role.isin(['test','QSO'])]
        for sid,f in data.groupby('sid'):
            ix=labels.get_indexer(f.group)
            if (ix<0).all():continue
            _,time,cov,j,_,_=old.apply(f,m,old.prod.CTX[2])
            base=f[['jx','jy']].to_numpy()
            ga=f.role.iat[0]=='test'
            known=f[['dxe','dxn']].to_numpy() if ga else None
            vals=[]
            for off in [naive,gl,free,curved]:
                zz=base-np.where((ix>=0)[:,None],off[ix],0)
                p,pm,h=old.trial(time,zz,cov,m[0],known)
                vals.extend(pm)
            if ga:
                p=old.fit_vector_motion(base,time,cov,2015.5)
                delta=(~f.kind.eq('APO/r')).to_numpy()[:,None]
                trials=[old.fit_vector_motion(base+(delta-d)*np.array([3.,-2.]),time,cov,2015.5,frozen_weight=p.weight) for d in (0.,.5,1.)]
                gauge.append([max(abs(p0.coeff[1]-trials[0].coeff[1])) for p0 in trials])
            cases.append([f.origin.iat[0],f.role.iat[0],sid,*vals])
    return cases,gauge

def main():
    global F
    F=load('eval')
    v=st.read('eval')
    g=st.G;h=g[g.role=='held']
    out=dict(has_r=np.isfinite(h.r).sum(),held=len(h),apertures={},pairs={},support={},positions={},roles={})
    for m,n in [(21,10),(22,5)]:
        q=g[g.role.eq('QSO')&g.r.ge(m)&g.r.lt(m+1)]
        out['apertures'][m]=apertures(h[(abs(h.span-REFSPAN)<=4)&(h.R>0)],n)
        out['pairs'][m]=dict(QG=shared(q,h),QQ=shared(q,None))
    pairs=[(k,i) for (_,k),i in F.groupby(['origin','component']).indices.items()]
    with old.ProcessPoolExecutor(max_workers=9,mp_context=old.get_context('fork')) as ex:
        a=list(ex.map(runone,pairs))
    out['plane_check']=np.max(sum((x[1] for x in a),[]),axis=0)
    frame=pd.DataFrame(sum((x[0] for x in a),[]))
    for role,s in frame.groupby(1):
        p=s.iloc[:,3:].to_numpy(float).reshape(len(s),4,2)
        out['support'][role]=dict(n=len(s),blocks=s[0].nunique(),p68=np.percentile(np.linalg.norm(p,axis=2),68,axis=0),offset=np.median(p,axis=0),
               paired=np.percentile(np.linalg.norm(p[:,::2]-p[:,1::2],axis=2),68,axis=0))
    for key,t in g.groupby('role'):
        f=F[F.sid.isin(t.sid)]
        out['roles'][key]=dict(camera=f.groupby('kind').size().to_dict(),input=t.groupby('point').size().to_dict(),
            groups=f.group.nunique(),coverage=[(t[k]>0).sum() for k in ['K','Msd','Mns','R']])
    for b in ['APO/r']+BANDS:
        a=v[v.kind==b]
        s=g.set_index('sid').loc[a.sid]
        y=a[[k+v0 for k in st.C for v0 in 'en']].to_numpy().reshape(len(a),-1,2)
        u=np.linalg.norm(y,axis=2)
        z=np.percentile(u,68,axis=0)
        base=st.C.index('local')
        bounds=[]
        for col in st.groups:
            r=np.stack([np.percentile(u[s[col].to_numpy()!=b0],68,axis=0) for b0 in s[col].unique()])
            bounds.append(st.delete_center(z-z[base],r-r[:,base:base+1]))
        out['positions'][b]=dict(p68=z,minus_local=st.env(bounds))
    save_json(D/'pair.json',clean(out))
if __name__=='__main__':main()
