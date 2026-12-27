"""Same tracks; use paired physical deletions rather than independent source errors."""
from .stellar_pair_v222 import *
from . import stellar_stats_v220 as st,stellar_checks_v220 as chk,stellar_final_v221 as last
from .stellar_stats_v221 import joint,paired,contrasts,counts,rnd,env,delete_center
from scipy.optimize import minimize

def read(stage):
    global FULL
    st.C=ORDER
    st.D=D
    st.pair=pair
    chk.contrasts=contrasts
    v=st.read(stage)
    d=read_summary(D/(stage+'.json'))
    st.X=st.X[:,:,:-2]
    FULL={}
    for i in range(d['blocks']):
        root=D/('private_'+d['signature']+'_%03d'%i)
        with np.load(root/'full.npz') as z:
            for key0 in ['cov','pred','halves','state']:
                a=np.stack([z[l+key0] for l in ORDER],axis=1)
                FULL.setdefault(key0,[]).append(a)
    FULL={k:np.concatenate(v) for k,v in FULL.items()}
    return v

def pair(g,fn,errors=True):
    a=fn(np.arange(len(g)))
    out=dict(**counts(g),estimate=rnd(a))
    if not errors:return out
    def vals(x):
        z=dict(value=x,dJ=x-x[0],dT=x-x[3],dG=x-x[4],dF=x-x[min(5,len(x)-1)])
        if x.shape[-1]==14:
            for i,label in [(0,'J'),(1,'T10'),(3,'T'),(4,'gal'),(5,'free')]:z['risk'+label]=joint(x,i)
        return z
    point=vals(a)
    tot=[]
    for split in st.splits(g):
        if split.max()<4:return out
        u=[vals(fn(np.flatnonzero(split!=j))) for j in range(split.max()+1)]
        tot.append({k:delete_center(point[k],[q[k] for q in u]) for k in point})
    out.update({k:rnd(env([u[k] for u in tot])) for k in point})
    return out

def tails(g,x):
    a=np.linalg.norm(x[:,:,:2],axis=2)>20
    r={}
    for b,k in [(0,1),(1,3),(0,3)]:
        n=[]
        for w in [a[:,b]&a[:,k],a[:,b]&~a[:,k],~a[:,b]&a[:,k]]:
            z=g[w].early.value_counts()
            n.append([sum(w),len(z),sum(z.head(3))])
        r[ORDER[b]+'-'+ORDER[k]]=n
    return r

def changes(g,x):
    d=x[:,1,:2]-x[:,3,:2];r=np.linalg.norm(d,axis=1)
    means=pd.DataFrame(d).groupby(g.origin.to_numpy()).mean().values
    z=[]
    for a in g.groupby('origin').indices.values():
        if len(a)>1:z.append((np.sum(d[a].sum(0)**2)-r[a]@r[a])/(len(a)*(len(a)-1)))
    return dict(median=np.median(d,0),rms=np.sqrt(np.mean(r*r)),quantile=np.percentile(r,[68,95]),over1=np.mean(r>1),
                field_rms=np.sqrt(np.mean((means**2).sum(1))),inner=np.mean(z) if z else None,
                hist=np.histogram(r,np.arange(0,5.1,.1))[0])

def observable(g):
    x=st.X[g.index]
    o=st.pm(g,st.X,True)
    o['sigma']=np.median(np.sqrt(x[:,:,[2,4]]),0)
    o['support']=[sum(g.T10app>0),sum(g.T01app>0),sum(g.R>0),sum(g.R),sum(g.Tapp==g.visits)]
    o['actual']=np.sum(np.linalg.norm(x[:,:,:2]-x[:,:1,:2],axis=2)>1.e-6,0)
    o['movement']=changes(g,x)
    hs=np.isfinite(x[:,0,7:9])
    o['leave']=np.bincount(hs[:,0].astype(int)+2*hs[:,1],minlength=4)
    o['tail']=tails(g,x)
    o['blocks']=[]
    for _,s in g.groupby('origin'):
        if len(s)<5:continue
        y=st.X[s.index,:,:2]
        o['blocks'].append([len(s),np.percentile(np.linalg.norm(y,axis=2),68,0),np.mean(y,0),st.SYN[s.index].mean(0).std(1)])
    def score(h):
        e,n,a,_,b=h[:,:,:5].transpose(2,0,1)
        p=np.hypot(e,n)
        return np.c_[np.median(e,0),np.median(n,0),np.percentile(p,68,0),100*(p>20).mean(0),100*(e*e<=a).mean(0),100*(n*n<=b).mean(0)]
    for name in ['allruns','allnights']:
        q=last.groups(g,name)
        a=np.array([score(np.delete(x,i,axis=0)) for i in q if len(g)-len(i)>=5])
        if len(a):
            z=a.copy()
            z[:,:,:2]=abs(z[:,:,:2])
            z[:,:,4:]=abs(z[:,:,4:]-68.27)
            def bounds(i):
                d=z-z[:,i:i+1];d[:,:,2]*=100/z[:,i:i+1,2]
                return np.stack([d.min(0),d.max(0)])
            o[name]=dict(n=len(a),riskJ=bounds(0),riskT=bounds(3))
    return o

def summarize(arg):
    name,i=arg;g=st.G.loc[i]
    o=observable(g)
    o['strata']={}
    for k,q in [('single',g.runs==1),('multi',g.runs>=2),('weak',g.Tapp<g.visits),('full',g.Tapp==g.visits),
                ('both',(g.T10app>0)&(g.T01app>0)),('active',g.R>0),('dual',np.isfinite(st.X[i,0,7:9]).all(1)),
                ('short',g.span<10),('long',g.span>=10),('few',g.nights<=5),('many',g.nights>5)]+[(str(t),g.cam==t) for t in g.cam.unique()]:
        s=g[q]
        if len(s)<5:continue
        u=st.pm(s,st.X,name.startswith('QSO') and k in ('single','multi','weak','active'))
        u.update(delta=changes(s,st.X[s.index]),tail=tails(s,st.X[s.index]))
        o['strata'][k]=u
    return name,o

def occupation(g,n):
    vals=[]
    for _,(i,xy,R) in st.field(g).items():
        z=np.random.default_rng(219).permutation(len(i))
        z=z[np.linalg.norm(xy[z],axis=1)<np.rad2deg(2*np.sin(np.deg2rad(.21)/2))][:n]
        if len(z)<n:continue
        vals.append(i[z])
    return vals

def calc(stage):
    v=read(stage)
    G=st.G
    out=dict(order=ORDER,metrics=st.tag,pm={},apertures={},positions={},extra={},fields={})
    tasks=[]
    for role,g in G.groupby('role'):
        if role=='cluster':
            out['cluster']=st.cluster(g)
            out['strata']=chk.cluster()
            out['balance']=last.cluster(g)
            continue
        if role in ('test','held','QSO'):tasks.append((role,g.index))
        if role=='held':out['apertures'][role]=chk.apertures(g,10)
        for l in [21,22]:
            t=g[g.r.ge(l)&g.r.lt(l+1)]
            if len(t)<5:continue
            label=role+str(l)
            tasks.append((label,t.index))
            if role=='QSO':
                n=10 if l==21 else 5
                out['apertures'][label]=chk.apertures(t,n)
                out['fields'][label]=last.fieldcheck(t,n)
            if role in ('HLC','GPS1+'):
                q=t[t.refmag.ge(l)&t.refmag.lt(l+1)]
                if len(q)>=5:out['extra'][label+'both']=st.pm(q,st.X,False)
        for l in np.arange(21,23.5,.5):
            t=g[g.r.ge(l)&g.r.lt(l+.5)]
            if len(t)>=5:out['extra'][role+str(l)]=st.pm(t,st.X,False)
    with old.ProcessPoolExecutor(max_workers=10,mp_context=old.get_context('fork')) as ex:
        out['pm']=dict(ex.map(summarize,tasks))
    for b in ['APO/r']+BANDS:
        if len(v):out['positions'][b]=st.positions(v,G.set_index('sid'),b)
    # Unconstrained stars have real motion; hide absolute scatter.
    for table in (out['pm'],out['extra']):
        for name,z in table.items():
            if name.startswith('ordinary'):
                for u in [z,*z.get('strata',{}).values()]:
                    u['estimate'][:,:10]=np.nan
                    for key0 in list(u):
                        if key0 not in ['n','visits','estimate','leave','held','support','strata','groups','runs','nights','actual','movement','eff']:del u[key0]
    save_json(D/('stats_'+stage+'.json'),clean(out))

def score(y,v):
    e,n=y[...,0],y[...,1]
    a,b,c=v[...,0],v[...,1],v[...,2]
    det=a*c-b*b
    q=(c*e*e+a*n*n-2*b*e*n)/det
    return np.log(2*np.pi)+.5*(np.log(det)+q),q

def calibration(y,v):
    nll,q=score(y,v)
    sig=np.sqrt(v[...,[0,2]])
    z=y/sig
    widths=[np.median(sig,0)]
    bands=[np.mean(abs(z)<=i,0)*100 for i in (1,2,3)]
    return dict(n=len(y),quantiles=np.percentile(z,[2.275,15.865,50,84.135,97.725],0),
        nmad=np.median(abs(z-np.median(z,0)),0)*1.4826,width=widths[0],cov1=bands[0],cov2=bands[1],tail3=100-bands[2],
        ellipse=[100*(q<=-2*np.log(p)).mean(0) for p in [.32,.05]],nll=nll.mean(0))

def estim(sub):
    w=sub.groupby(['bin','origin']).sid.transform('size').rdiv(1.)
    w=w/w.groupby(sub.bin).transform('sum')/2
    idx=sub.index
    res=[]
    for i in range(len(ORDER)):
        y=st.X[idx,i,:2];v=st.X[idx,i,2:5];a=VAR[idx,i,:3]
        def obj(x):
            return w.values@score(y,v+np.einsum('j,nji->ni',x-1,a))[0]+.02*np.sum(np.log(x)**2)
        fit=minimize(obj,np.ones(3),method='L-BFGS-B',bounds=[(.25,4)]*3)
        res.append(fit.x if fit.success else np.ones(3))
    return np.array(res)

def meancheck(g,N,a):
    fields=occupation(g,N)
    if not fields:return {}
    y=[];v=[]
    for i in fields:
        y.append(st.X[i,:,:2].mean(0))
        m=st.SYN[i].mean(0)
        vc=np.array([np.cov(z.T).ravel()[[0,1,3]] for z in m])
        u=st.X[i,:,2:5]-VAR[i,:,2]+np.einsum('nkj,nkjb->nkb',a[i,:,:2]-1,VAR[i,:,:2])
        v.append(u.mean(0)/N+vc*a[i[0],:,2:3])
    return calibration(np.array(y),np.array(v))

def errors(stage):
    global VAR
    g=st.G
    VAR=FULL['cov'][...,[1,1,3],[1,3,3]]
    h=g[g.role.eq('QSO')&g.r.ge(21)&g.r.lt(23)].copy()
    h['bin']=np.floor(h.r)
    s0=np.ones((len(g),len(ORDER),3))
    v=st.X[:,:,2:5];y=st.X[:,:,:2]
    if stage=='dev':
        params=estim(h)
        a=np.stack([params]*len(g))
        for field in h.origin.unique():
            z=h[h.origin!=field]
            a[g.origin==field]=estim(z)
    else:
        params=np.array(read_summary(D/'errors_dev.json')['fit'])
        a=np.stack([params]*len(g))
    v1=v+np.einsum('nkj,nkjb->nkb',a-1,VAR[:,:,:3])
    out=dict(fit=params,order=ORDER,sets={},fields={},prediction={},split={})
    for role,t in g.groupby('role'):
        for l in [0,21,22]:
            sub=t if not l else t[t.r.ge(l)&t.r.lt(l+1)]
            if len(sub)<5:continue
            i=sub.index
            k=role+str(l)
            if role not in ('ordinary','cluster'):
                z=out['sets'][k]={'E0':calibration(y[i],v[i]),'E1':calibration(y[i],v1[i]),'var':VAR[i].mean(0)}
                nll=score(y[i],v1[i])[0]-score(y[i],v[i])[0]
                delta=pd.DataFrame(nll).groupby(sub.origin.values).mean().values
                z['deltaNLL']=delta.mean(0)
                z['ci']=delete_center(delta.mean(0),[np.delete(delta,j,0).mean(0) for j in range(len(delta))]) if len(delta)>=5 else None
                if role=='QSO' and l:out['fields'][k]=[meancheck(sub,10 if l==21 else 5,b) for b in (s0,a)]
            for name,q in [('late',FULL['pred'][i,:,:6]),('early',FULL['pred'][i,:,6:]),('halves',FULL['halves'][i])]:
                ok=np.isfinite(q).all(axis=(1,2))
                if ok.sum()<5:continue
                z=q[ok]
                out['prediction'][k+name]=dict(p68=np.percentile(np.linalg.norm(z[:,:,:2],axis=2),68,0),
                    median=np.median(z[:,:,:2],0),**calibration(z[:,:,:2],z[:,:,[2,3,5]]))
    out['point_delta']=0.
    out['point_sha']=prev.hashlib.sha256(FULL['state'].tobytes()).hexdigest()
    save_json(D/('errors_'+stage+'.json'),clean(out))

def balanced(g):
    t=g.copy()
    t['colour']=np.floor(t.obs_gi/.5)
    t['quality']=np.floor(t.seeing/.5)
    t['baseline']=np.floor(t.span/5)
    t['multi']=t.runs>=2
    t['crowd']=t['shape']
    t['dim']=t.faint if 'faint' in t else t.r>=(19 if (t.role=='test').all() else 22)
    def one(s,keys):
        if not len(s) or s['dim'].nunique()<2:return
        n=s.groupby(keys+['dim']).size().unstack(fill_value=0)
        w=n.rdiv(n.min(axis=1),axis=0)
        a=w.stack().reindex(pd.MultiIndex.from_frame(s[keys+['dim']])).fillna(0).values
        if a.sum()<10:return
        u=np.where(s['dim'],1,-1)*a*2/a.sum()
        return dict(n=int((a>0).sum()),effective=2/(u@u),difference=np.einsum('i,ijk->jk',u,st.X[s.index,:,:2]))
    key='stratum' if 'stratum' in t else 'origin'
    extra=['colour','quality','multi','cam','baseline','crowd']
    return {','.join(c):one(t,[key]+c) for c in [[]]+[[v] for v in extra]+[extra]}


def historic(stage):
    if stage!='eval':return
    z=read_summary(base.D/'eval.json')
    groups=[]
    for i in range(z['blocks']):
        q=pd.read_parquet(base.D/('private_'+z['signature']+'_%03d'%i)/'src',columns=['sid','R'])
        groups.append(q)
    g=st.G
    ok=g.sid.isin(pd.concat(groups).query('R>0').sid)&(abs(g.span-chk.REFSPAN)<=4)
    out={}
    for l,n in [(21,10),(22,5)]:
        d=g[g.role.eq('QSO')&g.r.ge(l)&g.r.lt(l+1)&ok]
        out[str(l)]=dict(aperture=chk.apertures(d,n),check=last.fieldcheck(d,n),n=len(d),error=meancheck(d,n,np.ones((len(g),len(ORDER),3))))
    t=g[g.role.eq('cluster')]
    from .stellar_groups_v219 import _cluster_sample
    meta=pd.read_parquet(old.OUT/'private_cluster.parquet')
    x,b,a=_cluster_sample(t.join(meta.set_index('physical_id')[['on','faint','stratum']],on='physical_id'),'matched')
    out['balanced']=balanced(x)
    out['groupCov']={}
    for lab,w in [('bright',b),('faint',a),('difference',a-b)]:
        independent=np.einsum('n,nki->ki',w*w,st.X[x.index,:,2:5]-VAR[x.index,:,2])
        common=np.einsum('n,nkdi->kdi',w,st.SYN[x.index])
        out['groupCov'][lab]={'independent':independent,'shared':np.array([np.cov(u.T) for u in common])}
    save_json(D/'historic.json',clean(out))

if __name__=='__main__':
    for stage in sys.argv[1:]:
        print(stage,flush=True)
        if not (D/('stats_'+stage+'.json')).exists():calc(stage)
        else:read(stage)
        errors(stage)
        historic(stage)
