"""Common estimator of chromatic response with the actual J magnitude terms held fixed."""
from .stellar_work_v222 import *
from .stellar_work_v220 import grouped
from . import stellar_stats_v220 as st
from .stellar_stats_v222 import pair
KL=np.array([0,1,4,5,8,9])
LABELS=['J','Q','K','L','KL']

def partial(g,gaia,shuffle):
    if len(g)<20:return
    model=old.prod.CTX[2];coef=np.array(model['coefficient'])
    inv=np.linalg.inv(native(g))
    X=design(g,model['terms'])[:,:,KL]
    Y=g[['jx','jy']].to_numpy()
    if gaia:Y-=g[['dxe','dxn']].to_numpy()
    ids=pd.factorize(g.sid)[0]
    Y-=Y[np.unique(ids,return_index=True)[1][ids]]
    y=(inv@Y[...,None])[...,0]+X@coef[KL]
    if shuffle:
        g=g.copy()
        a=g.dc.to_numpy().copy()
        rng=np.random.default_rng(222)
        for u in g.groupby('group').indices.values():a[u]=rng.permutation(a[u])
        g['dc']=a
        X=design(g,model['terms'])[:,:,KL]
    cols=[X[:,:,j] for j in range(6)]
    n=len(cols)
    groups,labels=pd.factorize(g.group)
    if len(labels)>850:return
    N=2*len(labels)
    Z=sp.hstack([sp.csr_matrix(np.stack(cols+[y],axis=-1).reshape(len(g)*2,-1)),sp.eye(N,format='csr')[(2*groups[:,None]+np.arange(2)).ravel()]],format='csr')
    v=(2500+g[['sigma_east_mas','sigma_north_mas']].to_numpy()**2).reshape(-1)
    assert np.isfinite(Z.data).all()
    # whitened Gaia state or a free plane line
    a=np.concatenate([inv,g[old.GP].to_numpy().reshape(-1,2,5)],axis=2) if gaia else inv
    p=a.shape[-1]
    i=pd.factorize(g.sid)[0]
    V=sp.csr_matrix((a.ravel(),(np.repeat(np.arange(len(i)*2),p),(np.repeat(i,2)[:,None]*p+np.arange(p)).ravel())),shape=(2*len(g),(i.max()+1)*p))
    W=Z.multiply(1/v[:,None]).tocsr()
    A=grouped(a.transpose(0,2,1)@(a/v.reshape(-1,2,1)),i)
    if gaia:A[:,2:,2:]+=np.eye(5)
    U=V.T@W
    F=(Z.T@W-U.T@kernels.block(np.linalg.pinv(A,hermitian=True))@U).toarray()
    ix=list(range(n))+[len(cols)]
    rest=np.delete(np.arange(len(F)),ix)
    h=F[np.ix_(ix,rest)]
    G=F[np.ix_(ix,ix)]-h@np.linalg.pinv(F[np.ix_(rest,rest)],hermitian=True,rcond=1e-10)@h.T
    return (G+G.T)/2


def normal(arg):
    idx,gaia,shuffle=arg
    g=F.iloc[idx]
    return partial(g,gaia,shuffle)

def train():
    global F
    x=base.panel('dev')
    F=x[x.role.isin(['train','QSO'])&x.chrom&x.geom&x.pointlike&x.kind.isin(['APO/r']+BANDS)].copy()
    F['bin']=F.kind+'_'+np.floor(F.r*2).astype(str)+'_'+np.floor(F.obs_gi*2).astype(str)+'_'+np.floor(F.sec_z*4).astype(str)
    F['score']=pd.util.hash_pandas_object(F.physical_id,index=False)
    F=F.sort_values(['score','group']).reset_index(drop=True)
    ids=F.drop_duplicates(['bin','role','sid'])
    n=ids.groupby(['bin','role']).size().unstack(fill_value=0).min(1)
    match=ids[ids.groupby(['bin','role']).cumcount()<ids.bin.map(n)]
    mask=pd.MultiIndex.from_frame(F[['bin','sid']]).isin(pd.MultiIndex.from_frame(match[['bin','sid']]))
    out=dict(actual=old.prod.CTX[2],modes={})
    with old.ProcessPoolExecutor(max_workers=10,mp_context=old.get_context('fork')) as ex:
        for role in ('train','QSO'):
            for mode in ('all','shuffle','overlap','night'):
                g=F[F.role.eq(role)&(mask if mode=='overlap' else F.nightfold.ne(0) if mode=='night' else True)]
                tasks=[(v.index,role=='train',mode=='shuffle') for _,v in g.groupby(['origin','component'])]
                rows=list(ex.map(normal,tasks))
                a=[v for v in rows if v is not None]
                if not a:continue
                g=F.loc[np.concatenate([t[0] for t,r in zip(tasks,rows) if r is not None])]
                q=sum(a);N=q[:6,:6]
                def calc(u):return np.linalg.pinv(u[:6,:6],rcond=1.e-9)@u[:6,-1]
                sup=[]
                for band in BANDS:
                    s=g[g.kind==band]
                    z=s[['r','obs_gi','sec_z','fwhm','magnitude_error_median','p22','ra_deg','dec_deg']].to_numpy()
                    sup.append(dict(n=s.sid.nunique(),night=s.night.nunique(),group=s.group.nunique(),v=len(s),
                        q=np.nanpercentile(np.c_[z,np.arctan2(s.ze,s.zn)],[5,50,95],0) if len(s)>=5 else None))
                delta=np.array([calc(q-r) for r in a])
                cov=np.cov(delta.T)*(len(a)-1)**2/len(a) if len(a)>1 else np.zeros((6,6))
                out['modes'][role+mode]=dict(b=calc(q),rank=np.linalg.matrix_rank(N),condition=np.linalg.cond(N),blocks=len(a),
                     corr=N/np.maximum(1.e-30,np.sqrt(np.outer(N.diagonal(),N.diagonal()))),cov=cov,support=sup,n=g.sid.nunique(),
                     hash=sign(g[['physical_id','detection_id']]))
    global PARAM
    PARAM=out['modes']
    save_json(D/'colour.json',clean(out))
    return set(F.physical_id),set(F.detection_id),set(F.gid.dropna())-{''}

def trial(arg):
    k,i=arg
    g=F.iloc[i].sort_values(['sid','observation_time']).reset_index(drop=True)
    truth=g[['dxe','dxn']].to_numpy()
    m=old.prod.CTX[1][k]
    model=old.prod.CTX[2]
    _,t,c,j,_,_=old.apply(g,m,model)
    orig=np.asarray(model['coefficient'])[KL]
    X=(j@design(g,model['terms']))[:,:,KL]
    y,n,p=dict(layers(g,k,{},['J']))['J']
    sd=g.kind.eq('APO/r').values
    runs=g.group.str.rsplit(':',n=1).str[0].to_numpy()
    keys=pd.util.hash_pandas_object(g.physical_id,index=False).values
    nights=g.night.to_numpy()
    ok=g.role.eq('test')&g.kind.isin(BANDS)&g.pointlike&g.chrom&g.geom
    pos=g.loc[ok,'sid group kind dc dm ze zn fwhm ra_deg dec_deg night'.split()].copy()
    first=g.drop_duplicates('sid')
    src=first[['sid','role','origin','r']].copy()
    src['early']=runs[first.index]
    src['late']=g.groupby('sid').night.last().values
    src['visits']=g.groupby('sid').size().values
    src['allruns']=g[sd].group.groupby(g.sid).apply(lambda x:','.join(sorted(set(t.rsplit(':',1)[0] for t in x)))).values
    src['allnights']=g[~sd].night.groupby(g.sid).apply(lambda x:','.join(sorted(set(map(str,x))))).values
    for label in LABELS:
        model0=PARAM['QSOall' if label=='Q' else 'trainall']
        use=np.repeat([a['n']>=100 and a['night']>=5 and model0['rank']==6 for a in model0['support']],2)
        use&=np.array([s in label for s in 'KL']*3) if label!='Q' else True
        diff=use*(np.array(model0['b'])-orig)
        z=y-X@diff
        pos[[label+'e',label+'n']]=np.linalg.solve(j[ok],(z-truth)[ok,...,None])[:,:,0]
        rec=[]
        for sid,s in g.groupby('sid').indices.items():
            role=g.role.iat[s[0]]
            fit,pm,H=old.trial(t[s],z[s],c[s],m[0],truth[s] if role=='test' else None)
            dx=np.einsum('pni,nij->pj',H,X[s])*use
            dw=np.sqrt(np.maximum(0,np.diag(dx@model0['cov']@dx.T)))
            h=archive.predict(t[s],z[s],c[s],j[s],n[s],p[s],sd[s],nights[s],runs[s],int(keys[s[0]]),False)
            rec.append([*pm,np.hypot(h['Te'],h['Tn']) if h else np.nan,*dw])
        src[[label+a for a in ['e','n','pos','se','sn']]]=np.array(rec)
    return src,pos

def run():
    global F
    global PARAM
    if (D/'colour.json').exists():
        PARAM=read_summary(D/'colour.json')['modes']
        x=base.panel('dev')
        x=x[x.role.isin(['train','QSO'])]
        ids,dets,gids=set(x.physical_id),set(x.detection_id),set(x.gid.dropna())-{''}
    else:ids,dets,gids=train()
    f=base.panel('eval')
    F=f[f.role.isin(['ordinary','test','cluster','QSO'])].copy()
    assert not F.physical_id.isin(ids).any() and not F.detection_id.isin(dets).any() and not F.gid.isin(gids).any()
    with old.ProcessPoolExecutor(max_workers=12,mp_context=old.get_context('fork')) as ex:
        a,p=zip(*ex.map(trial,[(k,i) for (o,k),i in F.groupby(['origin','component']).indices.items()]))
    g=pd.concat(a,ignore_index=True)
    x=g[[l+t for l in LABELS for t in ['e','n','pos','se','sn']]].to_numpy().reshape(len(g),len(LABELS),5)
    st.pair=pair;st.C=LABELS
    pos=pd.concat(p,ignore_index=True)
    z=dict(order=LABELS,position={b:st.positions(pos,g.set_index('sid'),b) for b in BANDS},pm={})
    for role,u in g.groupby('role'):
        if role=='cluster':
            from .stellar_groups_v219 import _cluster_sample
            meta=pd.read_parquet(old.OUT/'private_cluster.parquet')
            mm=F.drop_duplicates('sid').set_index('sid')
            h,b,a=_cluster_sample(u.join(mm.physical_id,on='sid').join(meta.set_index('physical_id')[['on','faint','stratum']],on='physical_id'),'matched')
            z['cluster']=np.einsum('n,nij->ij',a-b,x[h.index,:,:2]);continue
        y=x[u.index]
        def stat(i):
            a=y[i]
            return np.column_stack([np.median(a[:,:,:2],0),np.percentile(np.linalg.norm(a[:,:,:2],axis=2),68,0),
                 np.nanpercentile(a[:,:,2],68,0),np.median(a[:,:,3:],0)])
        row=pair(u,stat)
        if role=='ordinary':
            for v in ['estimate','value','dJ','dT','dG','dF']:
                if v in row:row[v][...,:3]=np.nan
        z['pm'][role]=row
    save_json(D/'transfer.json',clean(z))
if __name__=='__main__':run()
