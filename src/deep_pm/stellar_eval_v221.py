"""Finite differences through local fits. Remove the exact per-source position null mode before differencing."""
from .stellar_stats_v221 import *
from .stellar_final_v221 import balanced

def part_graph(task):
    k,indices=task
    g=DATA.iloc[indices]
    params=read_summary(prev.D/'train.json')
    c=peel(g)
    result={};audit=[]
    if len(c)==0:return []
    names=pd.Index(sorted(c.group.unique()))
    # Same connected groups, independent of PM.
    v=c[c.role.eq('anchor')]
    E=sp.csr_matrix((np.ones(len(v)),(pd.factorize(v.sid)[0],names.get_indexer(v.group))))
    count,lab=sp.csgraph.connected_components(E.T@E)
    for u in range(count):
        labels=names[lab==u]
        if not 3<=len(labels)<=550:continue
        x=c[c.group.isin(labels)].copy()
        ref=x[x.role.eq('ref')]
        star=x[x.role.eq('anchor')]
        t=years(x.groupby('group').observation_time.mean().loc[labels])
        t-=t.mean()
        G,gr,gw,ge=system(ref,labels,'galaxy')
        S,sr,sw,se=system(star,labels,'free')
        A,ar,aw,ae=system(star,labels,'prior')
        if np.linalg.matrix_rank(G,tol=max(np.diag(G))*1.e-9)!=len(G)-1:continue
        try:
            P,F,condition=projectors(S,G,t)
            U=projectors(A,G,t)[0]
        except ValueError:continue
        W=np.linalg.pinv(G,hermitian=True,rcond=1.e-9)
        R=np.eye(len(t))-F@G

        pool=g[g.role.eq('test')&g.group.isin(labels)]
        if not len(pool):continue
        target=g[g.sid.eq(pool.sid.iat[0])]
        m=old.prod.CTX[1][k]
        _,yr,cov,_,_,_=old.apply(target,m,old.prod.CTX[2])
        ix=labels.get_indexer(target.group)
        def take(v):return np.where((ix>=0)[:,None],v[ix],0.)
        def col(f,lab):
            y,n,p=dict(layers(f,k,params,[lab]))[lab]
            X=native(f)@design(f,old.prod.CTX[2]['terms'])
            v=np.arange(len(labels))[:,None]
            wave=np.c_[np.cos(v),np.sin(v)]*10
            dx=labels.get_indexer(f.group)
            shared=np.where((dx>=0)[:,None],wave[dx],0.)
            w=np.random.default_rng(220+len(f)).normal(size=y.shape)
            gaia=(native(f)@f[old.GP].to_numpy().reshape(-1,2,5))@np.array([1.,-.2,.3,-.4,.5])
            return y,dict(group=-shared,k=-X[:,:,::4][:,:,:3].sum(2),M=-X[:,:,[2,3,6,7,10,11]].sum(2),
                          phot=-p.sum(2),anchor=w,prior=-gaia if f is star else np.zeros_like(y),
                          drift=(years(f.observation_time)-2015.5)[:,None]*np.array([1.,-1.]) if f is ref else np.zeros_like(y))
        def center(f,y):
            return y-y[np.unique(f.sid,return_index=True,return_inverse=True)[1][np.unique(f.sid,return_inverse=True)[1]]]
        for tag in ['local','star','prior','all']:
            lab='mix' if tag=='all' else 'J'
            r,dr=col(ref,'J')
            s,ds=col(star,lab)
            z,dz=col(target,lab)
            r=center(ref,r)
            s=s-star[['dxe','dxn']].to_numpy() if tag=='prior' else center(star,s)
            def solve(b,a):
                if tag=='local':return W@gr(b)
                return F@gr(b)+R@(U@ar(a) if tag=='prior' else P@sr(a))
            off=solve(r,s)
            y=z-take(off)
            fit,_,H=old.trial(yr,y,cov,m[0])
            for name in dr:
                if name=='prior' and tag!='prior':continue
                d=solve(dr[name],ds[name])
                target_step=dz[name] if name!='anchor' else np.zeros_like(z)
                analytic=np.einsum('pni,ni->p',H,target_step-take(d))
                for h in [.001,.002]:
                    plus=solve(r+h*dr[name],s+h*ds[name])
                    minus=solve(r-h*dr[name],s-h*ds[name])
                    referr=abs((plus-minus)/(2*h)-d).max()
                    def pm(a,point,fixed):
                        trial=old.fit_vector_motion(z+a*target_step-take(point),yr,cov,2015.5,frozen_weight=fit.weight if fixed else None)
                        return old.icrs_motion(*trial.coeff,m[0])['pm_icrs_masyr']
                    def diff(fixed):return abs((pm(h,plus,fixed)-pm(-h,minus,fixed))/(2*h)-analytic).max()
                    audit.append((tag,name,h,referr,diff(True),diff(False)))
    return audit

def actual_fields(g,n):
    keys=[];obs=[]
    for _,(i,xy,R) in st.field(g).items():
        v=np.random.default_rng(219).permutation(len(i))
        j=v[np.linalg.norm(xy[v],axis=1)<np.rad2deg(2*np.sin(np.deg2rad(.21)/2))][:n]
        if len(j)<n:continue
        q=st.G.loc[i[j]]
        keys.append([set(','.join(q[c]).split(',')) for c in ['allruns','allnights']])
        obs.append(np.einsum('iab,ikb->ka',R[j],st.X[i[j],:4,:2])/n)
    def score(v):
        a=np.sqrt(np.mean(np.sum(v**2,axis=2),0))
        return np.stack([a,factorial(a)[4:]])
    out={}
    for c in range(2):
        masks=np.unique([[x not in k[c] for k in keys] for x in set().union(*[k[c] for k in keys])],axis=0)
        ci=delete_center(score(np.array(obs)),[score(np.array(obs)[m]) for m in masks]) if masks.sum(1).min()>=2 else None
        out[c]=dict(patterns=len(masks),min_left=masks.sum(1).min(),ci=ci)
    return out

def main():
    global DATA
    DATA=panel('eval')
    with old.ProcessPoolExecutor(max_workers=10,mp_context=old.get_context('fork')) as ex:
        pieces=list(ex.map(part_graph,[(k,i) for (_,k),i in DATA.groupby(['origin','component']).indices.items()]))
    vals=pd.DataFrame(sum(pieces,[]),columns=['path','stimulus','step','ref','fixed','free'])
    out=dict(graphs=sum(bool(t) for t in pieces),tests={})
    for key0,t in vals.groupby(['path','stimulus','step']):
        a=t[['ref','fixed','free']].values
        out['tests'][str(key0)]=dict(n=len(t),errors=np.percentile(a,[50,95,100],axis=0),bad=np.sum(a>1e-5,axis=0))
    load_stage('eval')
    g=st.G[st.G.role=='cluster']
    t=g.join(pd.read_parquet(old.OUT/'private_cluster.parquet').set_index('physical_id')[['on','faint','stratum']],on='physical_id')
    t=t[t.on].copy()
    nb=[]
    for o in t.origin.unique():
        f=B/'v2.7/main-production/origins'/(o+'.parquet')
        assert digest(f)==read_summary(f.with_suffix('.json'))[f.name]
        a=pd.read_parquet(f,columns=['physical_id','has_neighbour_competition'])
        nb.append(a[a.physical_id.isin(t.physical_id)])
    t['shape']=t.physical_id.map(pd.concat(nb).set_index('physical_id').has_neighbour_competition)
    out['neighbours']=dict(missing=t['shape'].isna().sum(),flags=t['shape'].sum(),balanced=balanced(t))
    out['fields']={}
    for l,n in [(21,10),(22,5)]:
        d=st.G
        g=d[d.r.ge(l)&d.r.lt(l+1)&d.role.eq('QSO')&d.R.gt(0)&(abs(d.span-chk.REFSPAN)<=4)]
        out['fields'][l]=actual_fields(g,n)
    save_json(D/'numerical.json',clean(out))
if __name__=='__main__':main()
