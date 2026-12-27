"""Support diagnostics. Read only compact paired products. No target reselection by motion."""
from . import stellar_stats_v220 as st
from .stellar_work_v220 import np,pd,D,old,save_json,clean,sign,BANDS,read_summary
from .stellar_groups_v219 import ngc,REFSPAN,_cluster_sample
from scipy.spatial import cKDTree

def contrasts(z):
    return np.stack([z,z-z[0],z-z[st.C.index('local')],z-z[st.C.index('T')]])
def envelopes(a,t):
    values=[]
    for col in range(3):
        vals=np.unique(np.concatenate([r[col] for r in t]))
        keep=np.array([[q not in r[col] for r in t] for q in vals])
        keep=np.unique(keep,axis=0)
        if len(keep)<5 or keep.sum(1).min()<2:return None
        point=np.sqrt((a*a).sum(-1).mean(0))
        j=[contrasts(np.sqrt((a[mask]**2).sum(-1).mean(0))) for mask in keep]
        values.append(st.delete_center(contrasts(point),j))
    return st.env(values)
def apertures(g,n):
    d={}
    for name,(i,xy,R) in st.field(g).items():
        r=np.rad2deg(2*np.sin(np.deg2rad(.21)/2))
        x,y=xy.T
        pr=np.random.default_rng(219).permutation(len(i))
        u=pr[np.linalg.norm(xy[pr],axis=1)<r]
        a=r*np.sqrt(np.pi)/4
        s=pr[(abs(x[pr])<4*a)&(abs(y[pr])<a)]
        l,h=s[x[s]<0],s[x[s]>=0]
        def add(key,idx,w):
            w=R[idx]*w[:,None,None]
            m=st.G.loc[i[idx]]
            v=np.einsum('nab,nkb->ka',w,st.X[i[idx],:,:2])
            e=np.einsum('nab,nkdb->kda',w,st.SYN[i[idx]])
            d.setdefault(key,[]).append((v,e,[m[col].unique() for col in st.groups]))
        if len(u)>=n:
            add('mean',u[:n],np.full(n,1/n))
            k=n//2
            add('within',u[:n],np.r_[np.full(k,-1/k),np.full(n-k,1/(n-k))]/np.sqrt(2))
        if len(u)>=2*n:add('split',u[:2*n],np.repeat([-1.,1.],n)/n/np.sqrt(2))
        if min(len(l),len(h))>=n:add('strip',np.r_[l[:n],h[:n]],np.repeat([-1.,1.],n)/n)
    out={}
    for k,vals in d.items():
        v,e,roles=zip(*vals);v=np.array(v);e=np.array(e)
        diff=v[:,:,None,:]+e-e.mean(2,keepdims=True)
        vals=np.sqrt((diff**2).sum(-1).mean(0))
        rms=np.sqrt((v**2).sum(-1).mean(0))
        out[k]=dict(n=len(v),rms=rms,env=envelopes(v,roles),shared_delta_sd=(vals-vals[0]).std(1,ddof=1))
    return out

def cluster():
    g=st.G[st.G.role.eq('cluster')]
    meta=pd.read_parquet(old.OUT/'private_cluster.parquet')
    t=g.join(meta.set_index('physical_id')[['on','faint','stratum']],on='physical_id')
    x,b,a=_cluster_sample(t,'matched')
    p=st.X[x.index,:,:2]
    syn=st.SYN[x.index]
    r=np.random.default_rng(220)
    labels,blocks=pd.factorize(x.stratum)
    w=r.multinomial(len(blocks),np.full(len(blocks),1/len(blocks)),size=1000)[:,labels]
    def wt(m):
        z=w*m
        return z/z.sum(1,keepdims=True)
    result={}
    for lab,v,q in [('bright',wt(b),b),('faint',wt(a),a),('diff',wt(a)-wt(b),a-b)]:
        dp=np.einsum('n,nkdi->dki',q,syn)
        u=(v@p.reshape(len(x),-1)).reshape(len(v),len(st.C),2)
        if lab!='diff':u-=ngc.REF
        def intervals(z):
            n=np.linalg.norm(z,axis=2)
            return dict(vector=st.band(z),shift=st.band(z-z[:,0:1]),distance=st.band(n-n[:,0:1]))
        result[lab]=dict(strata=len(blocks),conditional=intervals(u),shared=intervals(u+(dp-dp.mean(0))[np.arange(len(w))%48]))
    return result

def motion(g):
    X=st.X[g.index,:,:2]
    def f(i):
        h=X[i]
        r=np.linalg.norm(h,axis=2)
        return np.percentile(r,68,axis=0)
    out={}
    for ref in ['J','local','T','mix','star','starM','starK']:
        val=f(np.arange(len(g)));refidx=st.C.index(ref)
        changes=[];gains=[]
        for labels in st.splits(g):
            if labels.max()<4:break
            reps=np.array([f(labels!=u) for u in range(labels.max()+1)])
            changes.append(st.delete_center(val-val[refidx],reps-reps[:,refidx:refidx+1]))
            gains.append(st.delete_center(100*(1-val/val[refidx]),100*(1-reps/reps[:,refidx:refidx+1])))
        if len(changes)==3:out[ref]=dict(delta=st.env(changes),gain=st.env(gains))
    return out
def summary():
    v=st.read('eval');g=st.G
    o=dict(cluster=cluster(),apertures={},motion={},support={},visits={},angle={})
    for m,n in [(21,10),(22,5)]:
        for role in ['QSO','held']:
            x=g[g.role.eq(role)&g.r.ge(m)&g.r.lt(m+1)]
            if len(x)>10:o['motion'][role+str(m)]=motion(x)
            y=x[(abs(x.span-REFSPAN)<=4)&(x.R>0)]
            o['apertures'][role+str(m)]=apertures(y,n)
    o['motion']['test']=motion(g[g.role.eq('test')])
    o['motion']['strict']=motion(g[(g.role=='test')&g.strict])
    for role,q in g.groupby('role'):
        obs=st.X[q.index]
        o['support'][role]=dict(membership=sign(q[['sid','physical_id']]),full=(q.R==q.visits).sum(),none=q.R.eq(0).sum(),
             partial=((q.R>0)&(q.R<q.visits)).sum(),change_p68=np.percentile(np.linalg.norm(obs[:,:,:2]-obs[:,0:1,:2],axis=-1),68,axis=0),
             predicted_error_p95=np.percentile(obs[:,:,5],95,axis=0),run1=q.runs.eq(1).sum(),missing_external_cov=np.sum(~np.isfinite(obs[:,0,2])))
    for b in ['APO/r']+BANDS:
        a=v[v.kind==b].copy()
        z=np.linalg.norm(a[['ze','zn']].to_numpy(),axis=1)
        o['angle'][b]=np.percentile(z,[.5,50,99.5])
        y=a[[c+u for c in st.C for u in 'en']].to_numpy().reshape(len(a),len(st.C),2)
        o['visits'][b]=dict(changed=(np.linalg.norm(y-y[:,0:1],axis=-1)>1.e-6).sum(0),
            group_count=a.group.nunique(),n=len(a),nights=a.night.nunique())
    save_json(D/'checks.json',clean(o))
if __name__=='__main__':summary()
