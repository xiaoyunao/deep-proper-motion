"""Read the completed fixed panel once. All releases contain only grouped statistics."""
from .stellar_work_v220 import (np,pd,D,B,os,sys,old,save_json,clean,read_summary,digest,OPTIONS,PARENT,BANDS,sign)
from . import stellar_groups_v219 as gr
from scipy.spatial import cKDTree
C=OPTIONS+list(PARENT)
groups=['origin','early','late']
tag=['E','N','P68','centered','MAD_E','MAD_N','tail','covE','covN','cov2','rw','weights','leaveNight','leaveRun']
comparisons=dict(zip(['C0','gal','k','L','J','T','mix','all'],['raw','C0','gal','k','L','J','joint','mix']))

def contrasts(x):
    values=[x,x-x[0],x-x[C.index('raw')],x-x[[C.index(comparisons.get(a,'J')) for a in C]],abs(x)-abs(x[0])]
    return np.stack(values)
def factorial(x):
    a,b,c,d=[x[C.index(i)] for i in ['00','S','N','SN']]
    return np.array([b-a,c-a,d-c,d-b,d-b-c+a])
def band(x):
    return np.percentile(x,[2.5,97.5],axis=0)
def delete_center(full,jack):
    n=len(jack)
    if n<5:return
    se=np.std(jack,axis=0)*np.sqrt(n-1)
    from scipy.stats import t
    u=t.ppf(.975,n-1)*se
    return np.stack([full-u,full+u])
def env(seq):
    if not seq or any(q is None for q in seq):return
    return np.stack([np.min([b[0] for b in seq],0),np.max([b[1] for b in seq],0)])
def rnd(x):
    return None if x is None else np.array(x).round(6)
def splits(g):
    return [pd.factorize(g[h])[0] for h in groups]
def counts(g):
    n=[g[q].nunique() for q in groups]
    ne=[1/(g[q].value_counts(normalize=True)**2).sum() for q in groups]
    return dict(n=len(g),groups=n,eff=rnd(ne),visits=int(g.visits.sum()),
       runs=len(set(','.join(g.allruns).split(','))),nights=len(set(','.join(g.allnights).split(','))))
def pair(g,fn,errors=True):
    a=fn(np.arange(len(g)))
    o=dict(**counts(g),estimate=rnd(a),factorial=rnd(factorial(a)))
    if not errors:return o
    lo=[];fs=[];gains=[];safety=[]
    def improvement(x):
        return 100*(1-x[:,2]/x[0,2])
    def guards(x):
        y=x[:,[0,1,2,6,7,8]].copy()
        y[:,0:2]=abs(y[:,0:2]);y[:,2]=100*y[:,2]/y[0,2]
        y[:,4:]=abs(y[:,4:]-68.27)
        return y-y[0]
    for z in splits(g):
        if z.max()<4:return o
        b=[fn(np.flatnonzero(z!=i)) for i in range(z.max()+1)]
        lo.append(delete_center(contrasts(a),[contrasts(t) for t in b]))
        fs.append(delete_center(factorial(a),[factorial(t) for t in b]))
        gains.append(delete_center(improvement(a),[improvement(t) for t in b]))
        if a.shape[1]==len(tag):safety.append(delete_center(guards(a),[guards(t) for t in b]))
    o.update(ci=rnd(env(lo)),interaction=rnd(env(fs)),gain=rnd(env(gains)),risk=rnd(env(safety)))
    return o

def pm(g,cube,errors=True):
    x=cube[g.index]
    def compute(i):
        u=x[i];p=u[:,:,:2]
        cen=np.median(p,axis=0)
        d=p-cen
        r=np.hypot(*p.transpose(2,0,1))
        e,n,ve,en,vn,rw,w,hn,hs=u.transpose(2,0,1)
        square=(e**2*vn+n**2*ve-2*e*n*en)/(vn*ve-en**2)
        return np.column_stack([cen,np.percentile(r,68,axis=0),np.percentile(np.hypot(*d.transpose(2,0,1)),68,axis=0),
              np.median(abs(d),axis=0)*1.4826,100*(r>20).mean(0),100*(e*e<=ve).mean(0),100*(n*n<=vn).mean(0),100*(square<=-2*np.log(.32)).mean(0),
              np.median(rw,0),np.mean(w>.01,0)*100,
              *[np.percentile(a[np.isfinite(a[:,0])],68,axis=0) if np.isfinite(a[:,0]).any() else np.full(len(C),np.nan) for a in (hn,hs)]])
    z=pair(g,compute,errors)
    z.update(held=np.isfinite(x[:,0,-2:]).sum(0),delta_median=rnd(np.median(x[:,:,:2]-x[:,0:1,:2],0)))
    return z

def positions(v,src,b):
    g=v[v.kind.eq(b)].copy()
    if not len(g):return dict(n=0)
    Y=g[[q+d for q in C for d in 'en']].to_numpy().reshape(len(g),len(C),2)
    unit=g[['ze','zn']].to_numpy()
    unit/=np.maximum(1.e-8,np.linalg.norm(unit,axis=1)[:,None])
    Y=np.concatenate([Y,np.einsum('nki,nij->nkj',Y,np.stack([unit,unit[:,::-1]*[-1,1]],axis=-1))],axis=2)
    A=g[['dc','dm','ra_deg','dec_deg','fwhm']].fillna(0).to_numpy()
    A[:,2]=((A[:,2]+180)%360)-180 if np.ptp(A[:,2])>180 else A[:,2]
    def center(x):
        a=pd.DataFrame(x)
        return x-a.groupby(g.group.to_numpy()).transform('mean').to_numpy()
    X=center(A);z=center(Y.reshape(len(g),-1))
    r=np.hypot(Y[:,:,0],Y[:,:,1])
    def stat(i):
        h=X[i];w=np.linalg.pinv(h.T@h)@(h.T@z[i])
        w=w.reshape(-1,len(C),4)
        return np.column_stack([w[0,:,2:],np.percentile(r[i],68,0),w[1,:,:2],np.median(Y[i,:,:2],0)])
    q=src.loc[g.sid].copy()
    q.visits=1
    o=pair(q,stat)
    o['stars']=g.sid.nunique()
    o['physical_groups']=g.group.nunique()
    o['curves']={}
    for c,x,idx,edges in [('color',A[:,0]+.7,[2,3],[-.6,.25,.6,1,1.5,2,3,4]),('mag',A[:,1]+21,[0,1],np.arange(15,22))]:
        rows=[]
        for l,h in zip(edges,edges[1:]):
            ok=(x>=l)&(x<h)
            if ok.sum()<30:continue
            rows.append(dict(x=np.median(x[ok]),n=int(ok.sum()),median=rnd(np.median(Y[ok][:,:,idx],0))))
        o['curves'][c]=rows
    return o

def rms_result(arr,draws):
    if not len(arr):return dict(fields=0)
    q=np.stack(arr)
    def val(v):return np.sqrt((v**2).sum(2).mean(0))
    x=val(q)
    out=dict(fields=len(q),rms=rnd(x),avg=rnd(q.mean(0)),shared_rms=rnd(np.sqrt(np.var(draws,axis=2,ddof=1).sum(-1).mean(0))))
    if len(q)>=5:
        j=np.stack([val(np.delete(q,i,axis=0)) for i in range(len(q))])
        out.update(ci=rnd(delete_center(x,j)),delta=rnd(delete_center(x-x[0],j-j[:,0:1])))
    return out
def field(g):
    out={}
    for _,t in g.groupby('origin'):
        u=gr.ngc.unit(t.ra,t.dec)
        center=np.median(u,axis=0)
        center/=np.linalg.norm(center)
        xy,rot=gr._geometry(t,center)
        out[_]=(t.index.to_numpy(),xy,rot)
    return out
def apertures(g,n):
    items={q:([],[]) for q in ['circle','split','strip']}
    for name,(i,xy,R) in field(g).items():
        x,y=xy.T
        order=np.random.default_rng(219).permutation(len(i))
        rad=np.rad2deg(2*np.sin(np.deg2rad(.21)/2))
        sel=order[np.linalg.norm(xy,axis=1)[order]<rad]
        half=rad*np.sqrt(np.pi)/4
        strip=order[((abs(x)<4*half)&(abs(y)<half))[order]]
        l=strip[x[strip]<0];r=strip[x[strip]>=0]
        def add(label,u,w):
            a=R[u]*w[:,None,None]
            items[label][0].append(np.einsum('nip,nkp->ki',a,X[i[u],:,:2]))
            items[label][1].append(np.einsum('nip,nkdp->kdi',a,SYN[i[u]]))
        if len(sel)>=n:add('circle',sel[:n],np.ones(n)/n)
        w=np.repeat([-1.,1.],n)/n
        if len(sel)>=2*n:add('split',sel[:2*n],w/np.sqrt(2))
        if min(len(l),len(r))>=n:add('strip',np.r_[l[:n],r[:n]],w)
    return {k:rms_result(*v) for k,v in items.items()}
def corr(q,h):
    f=q if h is None else pd.concat([q,h])
    vals=[];nr=[]
    for name,(i,xy,R) in field(f).items():
        pairs=cKDTree(xy).query_pairs(.50,output_type='ndarray')
        a,b=pairs.T
        c=np.isin(i,q.index)
        ok=(np.linalg.norm(xy[a]-xy[b],axis=1)>=.05)&((c[a]!=c[b]) if h is not None else True)
        if not ok.any():continue
        v=np.einsum('nip,nkp->nki',R,X[i,:,:2])
        vals.append(np.mean(v[a[ok]]*v[b[ok]],0));nr.append(ok.sum())
    if not nr:return dict(n=0)
    est=np.mean(vals,0)
    return dict(fields=len(vals),pairs=sum(nr),dot_axes=rnd(est),ci=rnd(delete_center(est,[(len(vals)*est-v)/(len(vals)-1) for v in vals])) if len(vals)>1 else None)
def cluster(g):
    meta=pd.read_parquet(old.OUT/'private_cluster.parquet')
    data=g.join(meta.set_index('physical_id')[['on','faint','stratum']],on='physical_id')
    out={'external':gr.ngc.REF,'counts':data.groupby(['on','faint']).size().to_dict()}
    for method,factor in [('matched',1),('raw',1),('background',1),('background',.5),('background',1.5)]:
        q=gr._cluster_sample(data,method,gr.ngc.RATIO*factor)
        if q is None:continue
        t,b,a=q
        sub=out[method+str(factor)]={}
        rng=np.random.default_rng(220)
        r=rng.exponential(size=(384,len(t)))
        def norm(u):
            w=u*r
            return w/w.sum(1)[:,None]
        z=X[t.index,:,:2];d=SYN[t.index]
        for tag,w,W in [('bright',b,norm(b)),('faint',a,norm(a)),('diff',a-b,norm(a)-norm(b))]:
            u=np.einsum('n,nki->ki',w,z)
            syn=np.einsum('n,nkdi->kdi',w,d)
            e=(W@z.reshape(len(t),-1)).reshape(len(r),len(C),2)
            e+=np.swapaxes(syn-syn.mean(1,keepdims=True),0,1)[np.arange(len(r))%48]
            res=u if tag=='diff' else u-gr.ngc.REF
            sub[tag]=dict(mean=rnd(u),res=rnd(res),norm=rnd(np.linalg.norm(res,axis=1)),ci=rnd(band(e)),shift=rnd(band(e-e[:,0:1])),shared=rnd(syn.std(1)))
    return out
def archive_check(g):
    out={}
    for lab,q in g.groupby('stage'):
        p=B/'v2.17'/('private_'+lab+'_fit.parquet')
        assert digest(p)==read_summary(p.with_name(lab+'_fit.json'))['sha']
        o=pd.read_parquet(p,columns=['physical_id','Te','Tn','Tcov','Je','Jn','Jcov','other_e','other_n','sample'])
        t=q.join(o.set_index('physical_id'),on='physical_id').dropna(subset=['Te'])
        if len(t):
            # Old files store (PM - external). Masked repeat stars now store PM.
            ext0=t.role.eq('ordinary')&t['sample'].isin(['GPS1+','HLC'])
            for key0 in ['J','T']:
                t.loc[ext0,[key0+'e',key0+'n']]+=t.loc[ext0,['other_e','other_n']].to_numpy()
            y=X[t.index,C.index('T')]
            v=y[:,[2,3,3,4]].copy()
            ext=t.role.isin(['HLC','GPS1+']).to_numpy()
            v[ext,0]-=t.error_e.to_numpy()[ext]**2;v[ext,3]-=t.error_n.to_numpy()[ext]**2
            jj=X[t.index,0]
            jv=jj[:,[2,3,3,4]].copy()
            jv[ext,0]-=t.error_e.to_numpy()[ext]**2;jv[ext,3]-=t.error_n.to_numpy()[ext]**2
            out[lab]=dict(n=len(t),masked=ext0.sum(),jpm=np.max(abs(jj[:,:2]-t[['Je','Jn']].to_numpy())),
                     jcov=np.nanmax(abs(jv-np.stack(t.Jcov))),pm=np.max(abs(y[:,:2]-t[['Te','Tn']].to_numpy())),cov=np.nanmax(abs(v-np.stack(t.Tcov))))
    return out
def part(task):
    name,ids,errors=task
    a=G.loc[ids]
    return name,pm(a,X,errors)
def read(stage):
    global X,G,SYN
    q=read_summary(D/(stage+'.json'))
    data=[];p=[];a=[];syn=[]
    for i in range(q['blocks']):
        base=D/('private_'+q['signature']+'_%03d'%i)
        for k,h in read_summary(base/'done.json')['sha'].items():assert digest(base/k)==h
        g=pd.read_parquet(base/'src')
        data.append(g)
        v=pd.read_parquet(base/'pm')
        assert v.groupby('sid').label.nunique().eq(len(C)).all()
        v=v.set_index(['sid','label']).reindex(pd.MultiIndex.from_product([g.sid,C]))
        p.append(v['e n ve ven vn reweight wdiff hn hs de dn'.split()].to_numpy().reshape(len(g),len(C),-1))
        a.append(pd.read_parquet(base/'positions'))
        with np.load(base/'syn.npz') as u:syn.append(np.stack([u[k] for k in C],axis=1))
    X=np.concatenate(p);G=pd.concat(data,ignore_index=True);SYN=np.concatenate(syn)
    assert G.sid.is_unique and np.isfinite(X[:,:,:2]).all()
    return pd.concat(a,ignore_index=True)
def main(stage):
    v=read(stage)
    global X
    direct=X[:,:,-2:];X=X[:,:,:-2]
    out=dict(order=C,metrics=tag,positions={},pm={},flow={},groups={},archive=archive_check(G))
    print(out['archive'],flush=True)
    t=G[G.role=='test']
    out['direct_gaia']=rnd(np.nanpercentile(np.linalg.norm(direct[t.index],axis=2),68,axis=0))
    for b in ['APO/r']+BANDS:
        out['positions'][b]=positions(v,G.set_index('sid'),b)
        ids=t.sid[(t.Msd>0)&(t.Mns>0)]
        out['positions'][b+'_common']=positions(v[v.sid.isin(ids)],G.set_index('sid'),b)
    print('positions done')
    if stage=='eval':out['cluster']=cluster(G[G.role=='cluster'])
    ranges={'bright':(-100,21),'21':(21,22),'22':(22,23),'22a':(22,22.5),'22b':(22.5,23),'23':(23,23.5)}
    tasks=[]
    for role,g in G.groupby('role'):
        flow=out['flow'][role]=counts(g)
        for k in ['K','L','JM','Kgal','Msd','Mns','R','strict']:
            flow[k]=[int((g[k]>0).sum()),int(g[k].sum())]
        flow['base_shift']=rnd(g[['sdshift','nsshift']].median().to_numpy())
        if role=='cluster':continue
        def add(key,t,errors=False):
            if len(t):tasks.append((role+'/'+key,t.index,errors))
        add('all',g,True);add('strict',g[g.strict],True)
        add('frame',g[g.R>0])
        for lab,(lo,hi) in ranges.items():
            s=g[g.r.ge(lo)&g.r.lt(hi)]
            add(lab,s,lab in ['21','22'])
            if lab in ['21','22']:
                add(lab+'/one',s[s.runs==1]);add(lab+'/multi',s[s.runs>1])
                if role in ['GPS1+','HLC']:add(lab+'/both',s[s.refmag.ge(lo)&s.refmag.lt(hi)])
        for a,sub in g.groupby('cam'):add('cam/'+str(a),sub)
    for lo,n in [(21,10),(22,5)]:
        for tag0,mask in [('parent',G.R>=0),('frame',G.R>0)]:
            g=G[mask&G.r.ge(lo)&G.r.lt(lo+1)&(abs(G.span-gr.REFSPAN)<=4)]
            q=g[g.role=='QSO'];h=g[g.role=='held']
            out['groups'][tag0+str(lo)]=dict(QQ=corr(q,None),QG=corr(q,h),Q=apertures(q,n),held=apertures(h,n))
    with old.ProcessPoolExecutor(max_workers=10,mp_context=old.get_context('fork')) as ex:
        for name,o in ex.map(part,tasks):out['pm'][name]=o
    import json
    p=D/('results_'+stage+'.json')
    tmp=p.with_suffix('.part')
    tmp.write_text(json.dumps(clean(out),separators=(',',':'),allow_nan=False))
    tmp.replace(p)
if __name__=='__main__':main(sys.argv[1])
