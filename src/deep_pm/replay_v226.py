"""Rebuild signed pairs by exposure. No zero-point scoring in this process."""
from .assemble_v226 import *
from .motion_v226 import fit4,held,sandwich,factor
from .coordinate_metric import fit_vector_motion
from .standard_motion import icrs_motion
from .verifycluster_v224 import _weights
import gc
IDX=[1,3]
CACHE={}
def base():
    check()
    prod.setup(B)
    assert digest(D/'T_positions.json')==digest(P/'positions.json')
    sign=read_summary(D/'T_positions.json')
    for k,r in sign['knots'].items():
        files=[NODE/f'private_{k}_{x}.npy' for x in ('keys','nodes','support')]
        assert list(map(digest,files))==r['sha']+[r['support']]
        CACHE[int(k)]=tuple(np.load(p,mmap_mode='r') for p in files)
def field(k,g):
    keys,u,s=CACHE[k]
    co=g.ra_deg.to_numpy(),g.dec_deg.to_numpy(),g.gi0.to_numpy(int)
    f=sum(w[:,None]*s[np.searchsorted(keys,q)] for q,w in grid.corners(*co))
    return grid.interpolate(*co,keys,u),f
def panels(v,hist):
    k=int(v.component.iat[0])
    m=prod.CTX[1][k]
    y,t,c,j,d,p=fit.apply(v,m,prod.CTX[2])
    n=m[3][v.gi0.to_numpy(int)]+d
    if hist:
        if old.grid.D!=B/("v2.19" if v.split.iat[0]=="outside" else "v2.17"):old.grid.LOOKUP.clear()
        old.grid.D=B/('v2.19' if v.split.iat[0]=='outside' else 'v2.17')
        old.grid.prepare_lookup(k)
        a,b,ok=old.lookup(v,k)
        assert np.array_equal(ok,v.support) and np.allclose(a,v[['te','tn']])
        loc=np.concatenate([a[:,None],b],1)
        support=np.full((len(v),4),np.nan)
        j0,n0,p0=dict(old.layers(v,k,{},['J']))['J']
        np.testing.assert_allclose(n,n0,atol=1.e-5)
        np.testing.assert_allclose(p,p0,atol=1.e-5)
        y=v[['jx','jy']].to_numpy()
        original=y-(j@a[...,None])[...,0]
        if (~ok).any():
            loc[~ok],support[~ok]=field(k,v[~ok])
    else:
        loc,support=field(k,v)
        original=None
    delta=(j@loc[:,0,:,None])[...,0]
    u=loc[:,1:]@j.transpose(0,2,1)
    assert np.isfinite(u).all() and np.isfinite(delta).all()
    return m[0],y,(y-delta,t,c,j,n+u,p),loc,support,original,n,d

def calibrate(c,j,kind,coef):
    if not coef:return c
    a,b=np.array([coef.get(band,(1.,50.)) for band in kind]).T
    return c*a[:,None,None]**2+(b[:,None,None]**2-2500*a[:,None,None]**2)*(j@j.transpose(0,2,1))

def pattern(early,night,t,id):
    half=np.zeros(len(t),bool)
    groups=[]
    for a,mask in enumerate([early,~early]):
        ix=np.flatnonzero(mask)
        labels=list(dict.fromkeys(night[ix[np.argsort(t[ix],kind='stable')]]))
        flip=hashlib.sha256(f'{id}/{a}/226'.encode()).digest()[0]%2
        half|=np.isin(night,labels[flip::2])
        groups.append(labels)
    return half,groups
def partial(args,center,sel):
    y,t,c,j,n,p=args
    f=fit_vector_motion(y[sel],t[sel],c[sel],2015.5)
    u=icrs_motion(*f.coeff,center)
    h=np.zeros((2,len(t),2))
    h[:,sel]=np.einsum('ij,jna->ina',u['state_jacobian'][IDX],f.influence)
    w=np.ones(len(t));w[sel]=f.weight
    return np.asarray(u['pm_icrs_masyr']),h,w
def difference(args,a,b):
    y,t,c,j,n,p=args
    h=a[1]-b[1]
    u,v=factor(h,n,p)
    # Shared native detection noise; latent IRLS inflation uses the fitted square-root scales.
    g=a[1]/np.sqrt(a[2])[None,:,None]-b[1]/np.sqrt(b[2])[None,:,None]
    cov=sandwich(g,c)+u.T@u/47+v@v.T
    return (*list(a[0]-b[0]),cov[0,0],cov[1,1],cov[0,1])
def split(id,args,center,early,night,kind,grp,full,out,err,alt=None):
    y,t,c,j,n,p=args
    half,(runs,nights)=pattern(early,night,t,id)
    if len(runs)>1 and len(nights)>1:
        a,b=[partial(args,center,q) for q in (half,~half)]
        if out is not None:out.append((id,'both','',*difference(args,a,b),*a[0],np.ptp(t[half]),np.ptp(t[~half])))
    if len(nights)>1:
        a,b=[partial(args,center,q|early) for q in (half,~half)]
        if out is not None:out.append((id,'late','',*difference(args,a,b),*a[0],np.ptp(t[early|half]),np.ptp(t[early|~half])))
    for side,units in enumerate([runs,nights]):
        if len(units)<2:continue
        for unit in units:
            sel=night==unit
            if np.sum(~sel)<2 or np.ptp(t[~sel])<=0:continue
            if not side and out is not None:
                a=partial(args,center,sel|~early)
                out.append((id,'single',unit,*difference(args,a,full),*a[0],np.ptp(t[sel|~early]),np.ptp(t)))
            if err is None:continue
            r,V,Va=held(*args,sel,alt=c if alt is None else alt)
            native=np.linalg.inv(j[sel])
            cov=native@c[sel]@native.transpose(0,2,1)
            for l,i in enumerate(np.flatnonzero(sel)):
                err.append((id,side,unit,grp[i],kind[i],len(r),*r[l],V[l,0,0],V[l,1,1],V[l,0,1],cov[l,0,0],cov[l,1,1],Va[l,0,0],Va[l,1,1],Va[l,0,1]))

def solve(task):
    ix,hist,repeat=task
    v=F.iloc[ix].reset_index(drop=True)
    center,y0,args,z,s,orig,n0,d=panels(v,hist)
    y,t,c,j,n,p=args
    kind=v.kind.to_numpy()
    early=kind=='APO/r'
    grp=v.group.astype(str).to_numpy()
    night=v.night.astype(str).to_numpy()
    night[early]=[x.rsplit(':',1)[0] for x in grp[early]]
    c1=calibrate(c,j,kind,WEIGHT)
    ce=calibrate(c,j,kind,ERROR) if ERROR else c1
    floors=np.array([(ERROR or WEIGHT).get(band,(1.,50.))[1] for band in kind])
    ids=v.physical_id.to_numpy()
    start=np.r_[np.flatnonzero(~v.physical_id.duplicated()),len(v)]
    if hist:
        gt=v[['dxe','dxn']].values
        gp=j@v[list(old.old.GP)].to_numpy().reshape(-1,2,5)
    records=[];holds=[];diff=[];hs=[];ww=[]
    for l,r in zip(start[:-1],start[1:]):
        a=slice(l,r)
        i=ids[l]
        assert ids[r-1]==i
        sub=(y[a],t[a],c1[a],j[a],n[a],p[a])
        e=early[a]
        state,V,L,R,Q,H,model=fit4(*sub,e,center,floors[a] if not ERROR else None)
        if ERROR and repeat!='check':
            L[:3]=0
            div=model.weight[:,None,None]
            floor=floors[a,None,None]**2*(j[a]@j[a].transpose(0,2,1))
            raw=(ce[a]-floor)/div
            L[0]=sandwich(H[:,e],raw[e]);L[1]=sandwich(H[:,~e],raw[~e]);L[2]=sandwich(H,floor/div)
            V=L.sum(axis=0);np.linalg.cholesky(V)
        h=H[IDX]
        target=v.use.iat[l] if hist else ''
        gaia=target=='gaia'
        truth=gt[a] if gaia else None
        ext=np.zeros((2,2))
        external=target in ('HLC','GPS1+')
        pm=state[2:].copy()
        if external:
            pm-=v[['other_e','other_n']].iloc[l].to_numpy(float)
            ext=np.diag(v[['error_e','error_n']].iloc[l].to_numpy(float)**2)
        if gaia:
            prior=fit_vector_motion(truth,t[a],c1[a],2015.5,frozen_weight=model.weight)
            pm-=icrs_motion(*prior.coeff,center)['pm_icrs_masyr']
            op=np.einsum('pni,nij->pj',h,gp[a])
            ext=op@op.T
        if hist:
            priorpm=old.old.trial(t[a],orig[a],c[a],center,truth)[1]
            if external:priorpm-=v[['other_e','other_n']].iloc[l].to_numpy(float)
        else:priorpm=np.full(2,np.nan)
        jpm=old.old.trial(t[a],y0[a],c[a],center,truth)[1]
        if external:jpm-=v[["other_e","other_n"]].iloc[l].to_numpy(float)
        w=model.weight
        full=(state[2:],h,w)
        if not v.night.iloc[a].isna().any() and (repeat in ('all','check') or (hist and target in ('gaia','cluster','validate'))):
            split(i,sub,center,e,night[a],kind[a],grp[a],full,diff,holds,ce[a])
        jac=j[a]
        lever=np.linalg.norm(h.transpose(1,0,2)@jac,axis=(1,2))
        amp=np.bincount(np.unique(night[a],return_inverse=True)[1].ravel(),weights=lever)
        support=s[a,0]>0
        hs.append(H.transpose(1,0,2).reshape(-1,8))
        ww.append(w)
        # Disentangle shared parent network, direct coefficients and local response.
        sep=np.array([factor(H,x,p[a])[0].var(0,ddof=1) for x in (n0[a]-d[a],d[a],n[a]-n0[a])])
        rec=dict(physical_id=i,jE=jpm[0],jN=jpm[1],ra=state[0],dec=state[1],E=state[2],N=state[3],xe=pm[0],xn=pm[1],old_e=priorpm[0],old_n=priorpm[1],
            cov=V.ravel(),parts=L.ravel(),response=R.astype('f4').ravel(),photo=Q.ravel(),external=ext.ravel(),separate=sep.ravel(),
            ve=V[1,1],vn=V[3,3],en=V[1,3],rho=V[1,3]/np.sqrt(V[1,1]*V[3,3]),numeric=np.linalg.cond(V),nfit=r-l,
            lever=amp.max()/amp.sum(),neff=amp.sum()**2/(amp@amp),baseline=np.ptp(t[a]),runs=len(set(night[a][e])),nights=len(set(night[a][~e])),
            active_s=int(support[e].sum()),active_n=int(support[~e].sum()),early=int(sum(e)),dom=night[a][amp_index(night[a],amp)])
        if hist:rec.update(sid=v.sid.iat[l],use=target)
        records.append(rec)
    h=np.vstack(hs)
    vv=pd.DataFrame(dict(detection_id=v.detection_id,weight=np.concatenate(ww),e=z[:,0,0],n=z[:,0,1],
        de=s[:,0],neff=s[:,2],largest=s[:,3],se=z[:,1:,0].std(1,ddof=1),sn=z[:,1:,1].std(1,ddof=1)))
    for b in range(8):vv['h'+str(b)]=h[:,b]
    meta=v.iloc[start[:-1]][['physical_id','origin','split','r','cell','sector','pointlike','passes','obs_gi','ra_deg','dec_deg','je','jn']] if hist else None
    q=pd.DataFrame(records)
    if hist:q=q.merge(meta,on='physical_id',validate='one_to_one')
    return (q,vv,pd.DataFrame(diff,columns='physical_id method unit de dn ve vn en a b span1 span2'.split()),
       pd.DataFrame(holds,columns='physical_id side unit group kind count de dn pe pn pen ve vn ae an aen'.split()))
def amp_index(night,amp):
    return np.flatnonzero(night==np.unique(night)[amp.argmax()])[0]

def run(path,g,hist=False,coef=None,repeats='none',cache=True,error=None):
    global F,WEIGHT,ERROR
    ERROR=error or {}
    WEIGHT=coef or {}
    path.mkdir(exist_ok=True)
    sig=hashlib.sha256((str(WEIGHT)+str(ERROR)+repeats+digest(D/'T_positions.json')+digest(Path(__file__))+digest(Path(__file__).with_name('motion_v226.py'))).encode())
    sig.update(pd.util.hash_pandas_object(g.detection_id,index=False).values.tobytes())
    receipt=path/'fits.json'
    if cache and receipt.exists():
        info=read_summary(receipt)
        if sig.hexdigest()==info['input'] and all(digest(path/(k+'.parquet'))==v for k,v in info['hashes'].items()):return info
    F=g.reset_index(drop=True)
    assert F.detection_id.is_unique and F.physical_id.nunique()==1+(F.physical_id.to_numpy()[1:]!=F.physical_id.to_numpy()[:-1]).sum()
    tasks=[]
    for (k,outside),x in F.groupby(['component',F.split.eq('outside') if hist else F.component.eq(-1)]):
        if hist:
            old.grid.D=B/('v2.19' if outside else 'v2.17')
            old.grid.LOOKUP.clear()
            old.grid.prepare_lookup(k)
        z=x.physical_id.ne(x.physical_id.shift()).cumsum()
        boundary=np.flatnonzero(np.r_[True,np.diff(z.to_numpy())!=0])
        cost=(z.to_numpy()[boundary]-1)/70+boundary/1800
        ix=np.r_[boundary[np.r_[True,np.diff(cost.astype(int))>0]],len(x)]
        tasks.extend((x.index[a:b].to_numpy(),hist,repeats) for a,b in zip(ix[:-1],ix[1:]))
    if hist:old.grid.LOOKUP.clear()
    trace('fit',path.name,len(F),len(tasks))
    with get_context('fork').Pool(max(1,N-2)) as pool:
        # Long runs have many leave-outs. Dispatch the longest first,
        # restore canonical row order before serialisation.
        ranks=sorted(range(len(tasks)),key=lambda i:-len(tasks[i][0]))
        seq=[None]*len(tasks)
        for i,arr in zip(ranks,pool.imap(solve,[tasks[i] for i in ranks])):
            seq[i]=arr
    files={};sizes={}
    for name,arr in zip(['ground','influence','splits','held'],zip(*seq)):
        f=pd.concat(arr,ignore_index=True)
        sizes[name]=len(f)
        files[name]=pack(f,path/(name+'.parquet'))
        if name=='ground':assert f.physical_id.is_unique
        if name=='influence':assert f.detection_id.is_unique and len(f)==len(F)
        del f
    info=dict(input=sig.hexdigest(),hashes=files,sizes=sizes)
    save_json(receipt,info)
    trace('fit done',sizes)
    del F,seq
    gc.collect()
    return info
def history():
    base()
    f=pd.read_parquet(HIST/'panel.parquet')
    hist=run(HIST/'W0',f,True)
    table=pd.read_parquet(HIST/'W0/ground.parquet')
    archive=old.D/'fits.json'
    verified(archive,read_summary(old.D/'public/score.json')['fits'])
    pieces=[pd.read_parquet(verified(old.D/'fit'/(name+'.pm'),hashes['pm']),columns=['sid','TE','TN','AE','AN'])
        for name,hashes in read_summary(archive).items()]
    q=table.merge(pd.concat(pieces),on='sid',validate='one_to_one')
    assert len(q)==len(table)
    d=abs(q[['TE','TN']].values-q[['old_e','old_n']].values)
    print('max PM replay',d.max(),flush=True)
    assert d.max()<1e-5
    u=q[q.use=='validate']
    assert [u.r.between(i,i+1,inclusive='left').sum() for i in [21,22]]==[467,333]
    cl=q[q.use=='cluster']
    x=pd.read_parquet(W/'private_cluster_check.parquet').set_index('physical_id').loc[cl.physical_id]
    pm=_weights(x)['matched1']@cl[['old_e','old_n']].values
    np.testing.assert_allclose(pm,[[-6.358,-1.738],[-6.326,-.644]],atol=.00051)
    slices={}
    for use,a in q.groupby('use'):
        for label,b in [('all',a)]+[(str(i),a[a.r.between(i,i+1,inclusive='left')]) for i in (21,22)]:
            if len(b)<5:continue
            raw=b[['old_e','old_n']].values
            slices[use,label]=dict(n=len(b),med=np.median(raw,0),p68=np.percentile(np.linalg.norm(raw,axis=1),68),
                nmad=1.4826*np.median(abs(raw-np.median(raw,0)),0),
                complete=np.median(b[['xe','xn']],0),err=np.median(np.sqrt(b[['ve','vn']]),0))
    seal('replay',dict(reconstructed=hist,archive=digest(archive),base=pm,peak=d.max(),samples=slices))
if __name__=='__main__':history()
