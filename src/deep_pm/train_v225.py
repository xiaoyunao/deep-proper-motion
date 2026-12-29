"""APO gauge. Estimate paired late-minus-early response within physical groups."""
from .prepare_v225 import *
from .stellar_work_v221 import old,native,grid,layers,design
from .physics_v224 import xyz
from scipy.spatial import cKDTree
BANDS=['DECam/'+b for b in 'griz']
def data():
    assert os.getenv('SLURM_JOB_ID') and digest(B/'v2.12/release.json')==old.BASE
    assert digest(D/'roles.parquet')==read_summary(D/'public/prepare.json')['sha']
    g=panels()
    s=pd.read_parquet(D/'roles.parquet').set_index('sid')
    for c in ['use','sector','cell','passes']:
        g[c]=g.sid.map(s[c])
    assert g.use.notna().all()
    old.prod.setup(B)
    old.ker.ND=48
    old.setup_targets(g)
    return g.sort_values(['sid','observation_time']).reset_index(drop=True)
def diff(f):
    parts=[]
    for k,v in f.groupby('component'):
        g=v.copy()
        y=g[['jx','jy']]-g.groupby('sid')[['jx','jy']].transform('first')
        g[['e','n']]=np.linalg.solve(native(g),y.to_numpy()[...,None])[...,0]
        sd=g.kind.eq('APO/r')
        x=g[sd].groupby('sid')[['e','n']].mean()
        g[['e','n']]-=x.reindex(g.sid).to_numpy()
        g['early']=g.sid.map(g[sd].groupby('sid').group.first())
        parts.append(g[~sd])
    return pd.concat(parts)
def subtract(X,group,wt):
    i=pd.factorize(group)[0]
    d=np.bincount(i,wt)
    return X-np.column_stack([np.bincount(i,wt*x)/d for x in X.T])[i]
def fit(g,kink):
    if g.sid.nunique()<30:return {}
    u=g.dm.to_numpy()
    X=np.column_stack([u,np.maximum(0,u),g.dc,g.dc*g.ze.fillna(0),g.dc*g.zn.fillna(0),g.e,g.n])
    assert np.isfinite(X).all()
    w=1/g.groupby('sid').sid.transform('size').to_numpy(float)
    for _ in range(8):
        for c in ['group','early']:
            X=subtract(X,g[c],w)
    x=X[:,:-2] if kink else X[:,[0,2,3,4]]
    y=X[:,-2:]
    idx=pd.factorize(g.origin)[0]
    q=w
    for _ in range(6):
        z=np.linalg.pinv(x.T*q@x)@(x.T*q@y)
        res=y-x@z
        q=w/np.maximum(1,np.linalg.norm(res,axis=1)/200)
    dim=1+int(kink)
    infl=((np.linalg.pinv(x.T*q@x)@(x.T*q))[:dim].T[:,:,None]*res[:,None,:])
    pert=np.zeros((48,dim,2))
    for i,o in enumerate(pd.unique(g.origin)):
        a=np.random.default_rng(int(pd.util.hash_pandas_object(pd.Series([o]),index=False).iat[0])^225)
        pert+=a.choice([-1.,1.],(48,1,1))*infl[idx==i].sum(0)
    info={}
    for h,t in g.groupby(np.floor(2*g.r)):
        def neff(c):
            a=t.groupby(c).sid.nunique().values
            return a.sum()**2/(a@a)
        info[int(h)]=[t.sid.nunique(),neff('early'),neff('group'),t.night.nunique(),float(np.std(x[g.r.floordiv(.5).eq(h),0]))]
    cond=np.linalg.cond(x*np.sqrt(w[:,None]))
    ok=[h for h,(n,e,l,t,r) in info.items() if n>=30 and min(e,l)>=5 and r>1e-4 and cond<=1e6]
    return dict(n=g.sid.nunique(),visits=len(g),origin=int(idx.max()+1),cond=cond,support=info,beta=z[:dim],
      allowed=ok,pert=pert,se=pert.std(0,ddof=1),residual=np.median(abs(res),0))
def coeff(v):
    return {b:[fit(v[v.kind.eq(b)],k) for k in [False,True]] for b in BANDS}
def shift(g,models,kink=False,draw=False):
    val=np.zeros((len(g),2))
    der=np.zeros_like(val)
    pert=np.zeros((len(g),48,2)) if draw else None
    for b in BANDS:
        m=models[b][int(kink)]
        if not m:continue
        sel=g.kind.eq(b)&g.pointlike&g.magok&np.floor(g.r*2).isin(m['allowed'])
        u=g.dm[sel].to_numpy()
        x=np.column_stack([u,np.maximum(0,u)])[:,:1+int(kink)]
        val[sel]=x@m['beta']
        der[sel]=np.column_stack([np.ones(len(u)),u>0])[:,:x.shape[1]]@m['beta']
        if draw:pert[sel]=np.einsum('na,dak->ndk',x,m['pert'])
    return val,der,pert
def main():
    g=data()
    dev=g[g.use.eq('development')]
    v=diff(dev)
    v=v[v.pointlike&v.magok&v.r.between(17,23,inclusive='left')&v.kind.isin(BANDS)].copy()
    print('training',len(v),v.sid.nunique(),dev[dev.passes.eq(127)&dev.r.between(22,23,inclusive='left')].sid.nunique(),flush=True)
    assert set(dev.sid).isdisjoint(g.sid[g.use.ne('development')])
    out={'roles':digest(D/'roles.parquet'),'code':digest(Path(__file__)),'fits':{},'inner':{}}
    models={}
    for fold in range(6):
        test=g[g.sector.eq(fold)] if fold<5 else g[g.use.isin(['gaia','cluster','HLC','GPS1+','ordinary'])]
        a=v[v.sector.ne(fold)].copy()
        if fold<5:
            ra,dec=hp.pix2ang(32,a.cell.to_numpy(),lonlat=True)
            angle=np.abs(((ra-fold*72+180)%360)-180)-36
            a=a[np.sin(np.deg2rad(np.minimum(angle,90)))*np.cos(np.deg2rad(dec))>np.sin(np.deg2rad(1.3)+hp.max_pixrad(32))]
        else:
            ref=test.drop_duplicates('sid')
            a=a[cKDTree(xyz(ref.ra_deg,ref.dec_deg)).query(xyz(a.ra_deg,a.dec_deg))[0]>2*np.sin(np.deg2rad(1))]
        blocked=dev[dev.group.isin(test.group)|dev.night.isin(test.night)]
        for label,sub in [('normal',a),('strict',a[~a.sid.isin(blocked.sid)])]:
            m=coeff(sub)
            models[fold,label]=m
            out['fits'][str(fold)+label]={b:[{k:r[k] for k in r if k!='pert'} for r in mm] for b,mm in m.items()}
        inner=[]
        for j in sorted(a.sector.unique()):
            u=a[a.sector.eq(j)]
            h=a[a.sector.ne(j)]
            if len(h)==0:continue
            m=coeff(h)
            for i in [0,1]:
                y=shift(u,m,i)[0]
                for hi in [False,True]:
                    sel=u.r.between(22,23,inclusive='left')&((not hi)|u.passes.eq(127))
                    n=u[sel].sid.nunique()
                    if n<10:continue
                    z=u[sel]
                    def score(Y):
                        w=1/z.groupby('sid').sid.transform('size').to_numpy()
                        X=np.column_stack([z.dm,z.dc,Y])
                        X=subtract(X,z.group,w)
                        return np.linalg.lstsq(X[:,:2]*np.sqrt(w[:,None]),X[:,2:]*np.sqrt(w[:,None]),rcond=None)[0][0]
                    oldy=z[['e','n']].values
                    inner.append([j,i,hi,n,score(oldy),score(oldy-y[sel])])
        out['inner'][fold]=inner
        print('fold',fold,len(a),[t[0].get('allowed') for t in models[fold,'normal'].values()],flush=True)
    import pickle
    path=D/'models.pkl'
    path.write_bytes(pickle.dumps(models))
    out['sha']=digest(path)
    save_json(D/'public/train.json',clean(out))
if __name__=='__main__':main()
