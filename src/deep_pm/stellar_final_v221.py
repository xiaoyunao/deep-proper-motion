"""Verify all paired checkpoints, replay an original J block and construct the signed result index."""
from .stellar_stats_v221 import *
from .stellar_final_v220 import contrasts as paired_trend
from .stellar_groups_v219 import _cluster_sample,ngc
import hashlib

def groups(g,c):
    pos={}
    for i,row in enumerate(g[c].values):
        for v in row.split(','):pos.setdefault(v,set()).add(i)
    return [np.array(sorted(p)) for p in set(tuple(sorted(x)) for x in pos.values())]

def sensitivity(g):
    if len(g)<5:return {}
    x=st.X[g.index][:,[0,3],:5]
    def score(h):
        e,n,a,_,b=h.transpose(2,0,1)
        u=np.median(h[:,:,:2],0)
        p=np.percentile(np.hypot(e,n),68,axis=0)
        v=np.c_[abs(u),100*p/p[0],100*(np.hypot(e,n)>20).mean(0),abs(100*(e*e<=a).mean(0)-68.27),abs(100*(n*n<=b).mean(0)-68.27)]
        return np.r_[u.ravel(),v[1]-v[0]]
    base=score(x)
    result={'estimate':base}
    for c in ['allruns','allnights']:
        rows=groups(g,c)
        v=[score(np.delete(x,i,axis=0)) for i in rows if len(g)-len(i)>=5]
        result[c]=dict(patterns=len(rows),usable=len(v),ci=delete_center(base,v) if len(v)==len(rows) else None)
    return result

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
        return dict(n=int((a>0).sum()),effective=2/(u@u),difference=np.einsum('i,ijk->jk',u,st.X[s.index,:4,:2]))
    key='stratum' if 'stratum' in t else 'origin'
    extra=['colour','quality','multi','cam','baseline','crowd']
    return {','.join(c):one(t,[key]+c) for c in [[]]+[[v] for v in extra]+[extra]}

def trend(g):
    out=[]
    for col,x in [('r',np.arange(16,24,.5)),('obs_gi',np.arange(-1,4.1,.5))]:
        for l,h in zip(x,x[1:]):
            t=g[g[col].ge(l)&g[col].lt(h)]
            if len(t)<5:continue
            y=st.X[t.index,:4,:2]
            a=np.median(y,0)
            v=[delete_center(a,[np.median(y[i!=j],0) for j in np.unique(i)]) for i in st.splits(t)]
            out.append(dict(col=col,l=l,x=t[col].median(),n=len(t),median=a,ci=env(v)))
    return out

def fieldcheck(g,n):
    values=[]
    for name,(i,xy,R) in st.field(g).items():
        idx=np.random.default_rng(219).permutation(len(i))
        idx=idx[np.linalg.norm(xy[idx],axis=1)<np.rad2deg(2*np.sin(np.deg2rad(.21)/2))][:n]
        if len(idx)!=n:continue
        x=np.einsum('nab,nkb->nka',R[idx],st.X[i[idx],:,:2])
        l=n//2
        a,b=x[:l].mean(0),x[l:].mean(0)
        values.append([a,b])
    if not values:return {}
    a,b=np.stack(values,axis=1)
    q=(l*a+(n-l)*b)/n
    p=(a*b).sum(2).mean(0)
    r=(q*q).sum(2).mean(0);d=((a-b)**2).sum(2).mean(0)/2
    if n%2==0:np.testing.assert_allclose(r-d/2,p,atol=1e-8)
    return dict(fields=len(a),halves=[l,n-l],dot=p,R2=r,D2=d,means=q.mean(0),gap=r-d/2-p)

def cluster(g):
    meta=pd.read_parquet(old.OUT/'private_cluster.parquet')
    t=g.join(meta.set_index('physical_id')[['on','faint','stratum']],on='physical_id')
    x,b,a=_cluster_sample(t,'matched')
    def means(omit):
        q=st.X[x.index,:,:2].copy()
        keep=np.ones(len(q));keep[omit]=0
        if min(b@keep,a@keep)==0:return
        return np.einsum('i,ijk->jk',keep*(a/(a@keep)-b/(b@keep)),q)
    intervals={}
    for c in ('allruns','allnights'):
        z=groups(x,c)
        y=[means(i) for i in z]
        intervals[c]=dict(n=len(z),ci=delete_center(means([]),y) if all(v is not None for v in y) else None)
    return dict(balance=balanced(x),groups=intervals,curves=trend(x),neff=[1/(a@a),1/(b@b)])

def extras(stage):
    v,direct=load_stage(stage)
    G=st.G
    out=dict(sensitivity={},trends={},balance={},marginal={},fields={},power={})
    for role,g in G.groupby('role'):
        if role=='cluster':
            out['cluster']=cluster(g)
            continue
        if role in ['test','HLC','GPS1+','QSO']:
            out['trends'][role]=trend(g)
            out['balance'][role]=balanced(g)
            out['marginal'][role]=paired_trend(g,st.X[:,:4])
        if role=='held':out['fields'][role]=fieldcheck(g,10)
        if role in ['HLC','GPS1+','QSO']:
            for l in (21,22):
                t=g[g.r.ge(l)&g.r.lt(l+1)]
                if len(t)<5:continue
                lab=role+str(l)
                if role=='QSO':out['fields'][lab]=fieldcheck(t,10 if l==21 else 5)
                out['sensitivity'][lab]=sensitivity(t)
                a=[];e=[]
                for _,u in t.groupby('origin'):
                    if len(u)<5:continue
                    a.append(st.X[u.index,:4,:2].mean(0))
                    e.append(st.SYN[u.index,:4].mean(0))
                if len(a)>=2:
                    mu=np.mean(a,0)
                    sd=np.std(a,0,ddof=1)
                    floor=np.std(np.mean(e,0),axis=1,ddof=1)
                    budget=(np.maximum(.30-abs(mu),0)/1.96)**2-floor**2
                    out['power'][lab]=dict(k=len(a),mu=mu,sd=sd,shared=floor,
                        delta95=1.96*np.std(np.array(a)-np.array(a)[:,:1],0,ddof=1)/np.sqrt(len(a)),
                        required=np.where(budget>0,np.ceil(sd**2/np.maximum(1e-30,budget)),np.nan))
    save_json(D/('extras_'+stage+'.json'),clean(out))

def replay(stage):
    from .unified_fit_v212 import fit as production
    f=panel(stage)
    sig=read_summary(D/f'{stage}.json')
    index=[]
    oldcheck={}
    for i,((o,k),g) in enumerate(f.groupby(['origin','component'])):
        block=D/('private_'+sig['signature']+'_%03d'%i)
        tags=read_summary(block/'done.json')['sha']
        for file,h in tags.items():assert digest(block/file)==h
        src=pd.read_parquet(block/'src')
        sel=g[g.sid.isin(src.sid)].sort_values(['sid','observation_time']).reset_index(drop=True)
        assert src.sid.tolist()==sel.sid.unique().tolist() and len(sel)==src.visits.sum()
        vals=pd.read_parquet(block/'pm')
        index.append(dict(folder=block.name,hash=tags,members=sign(sel[['physical_id','detection_id','observation_time','group']]),
                selection=sign(src[['physical_id','role','visits']]),n=len(src),J=sign(vals[vals.label=='J'])))
        if stage in ('dev','eval'):
            history=read_summary(prev.D/f'{stage}.json')
            oldblock=prev.D/('private_'+history['signature']+'_%03d'%i)
            for file,h in read_summary(oldblock/'done.json')['sha'].items():assert digest(oldblock/file)==h
            q=pd.read_parquet(oldblock/'pm').set_index(['sid','label'])
            v=vals.set_index(['sid','label'])
            for a,b in [('J','J'),('T','T'),('joint','joint'),('SN','SN'),('badmix','mix'),('old','all'),('oldstar','star'),('star','star'),('all','all')]:
                diff=v.xs(a,level=1).sort_index()-q.xs(b,level=1).sort_index()
                assert len(diff)==len(src)
                oldcheck[a]=np.maximum(oldcheck.get(a,np.zeros(2)),[diff[['e','n']].abs().max().max(),diff[['ve','ven','vn']].abs().max().max()])
        if i:continue
        m=old.prod.CTX[1][k]
        base,t,c,j,d,p=old.apply(sel,m,old.prod.CTX[2])
        gi=sel.gi0.to_numpy(int)
        y=base-(m[2][gi]-old.prod.CTX[-1][k][2][gi])
        e=np.max(abs(y-sel[['jx','jy']].to_numpy()))
        jtable=vals[vals.label=='J'].set_index('sid')
        errors=[]
        for sid,v in sel.groupby('sid'):
            u=v.index
            row=jtable.loc[sid]
            fit,pm,H=old.trial(t[u],y[u],c[u],m[0],v[['dxe','dxn']].to_numpy() if row.name in set(src.sid[src.role=='test']) else None)
            z=production(y[u],t[u],c[u],j[u],v.kind.eq('APO/r').to_numpy(),v.group.to_numpy(),m[0],m[3][gi[u]],d[u],np.nan_to_num(p[u]))
            cov=np.array(z[4]).reshape(4,4)[[1,3]][:,[1,3]]
            role=src.loc[src.sid==sid,'role'].iat[0]
            if role=='test':
                a=np.einsum('pni,nij->pj',H,j[u]@v[old.GP].to_numpy().reshape(-1,2,5))
                cov+=a@a.T
            if role in ('HLC','GPS1+'):
                pm-=v[['other_e','other_n']].iloc[0].to_numpy()
                cov+=np.diag(v[['error_e','error_n']].iloc[0].to_numpy()**2)
            errors.append([abs(row[['x','y']].to_numpy()-fit.coeff[0]).max(),
               abs(row[['e','n']].to_numpy()-pm).max(),abs(row[['ve','ven','vn']].to_numpy()-cov.ravel()[[0,1,3]]).max()])
    dest=D/('private_index_'+stage+'.json')
    save_json(dest,clean(index))
    maxima=np.max(errors,0)
    pred=read_summary(D/('stats_'+stage+'.json'))['pm']
    res={}
    for role in ('test','held','QSO'):
        if role not in pred:continue
        stack=[]
        for record in index:
            df=pd.read_parquet(D/record['folder']/'src')
            q=pd.read_parquet(D/record['folder']/'pm')
            stack.append(q[q.label.eq('J')&q.sid.isin(df.sid[df.role.eq(role)])])
        a=pd.concat(stack)
        assert len(a)==pred[role]['n']
        res[role]=abs(np.percentile(np.hypot(a.e,a.n),68)-pred[role]['estimate'][0][2])
    save_json(D/f'proof_{stage}.json',clean(dict(index=digest(dest),n=sum(a['n'] for a in index),first=len(errors),
            xy_delta=e,maxima=maxima,report=res,prior=oldcheck,release=old.BASE,
            failures=int((np.max(errors,axis=1)>1.e-5).sum()))))
if __name__=='__main__':
    from .stellar_checks_v221 import injection
    for stage in sys.argv[1:]:
        if stage=='open':continue
        if stage.startswith('J-'):
            from .stellar_release_v221 import release
            release(stage[2:])
            continue
        if stage=='inject':injection('eval');continue
        if stage.startswith('replay-'):replay(stage[7:]);continue
        extras(stage)
