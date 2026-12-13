"""Static response relative to APO in matched observing conditions; no adoption."""
from .stellar_frames_v213 import *
from .stellar_model_v213 import demean

def contrasts(df,k):
    s=MODEL[k]['point']
    if not s or k=='APO/r':return {}
    col=s['colour']
    v=df[df.kind.eq(k)&df.sid.isin(EARLY.index)].copy()
    if not len(v):return {}
    v['c']=proxy(v,col)
    v=v[np.isfinite(v.c+v.mag+v.z+v.fwhm)&v.c.between(*s['domain'])&v.mag.between(*s['m_domain'])]
    if not len(v):return {}
    # Average multiple same-instrument detections after removing the fitted zenith term.
    v[['e','n']]=residual(v)
    v[['e','n']]-=EARLY.loc[v.sid,['e','n']].to_numpy()
    v['sr']=EARLY.loc[v.sid,'mag'].to_numpy()
    v=v[v.sr.notna()].copy()
    v['pop']=v['sample'].isin(['train','test'])
    v['dev']=v['sample'].isin(['test','held'])
    # Same physical group and origin, coarse magnitude, colour, seeing & tan(z) balance.
    keys=[v.group,v.origin,np.floor(v.mag),np.floor(v.c/.4),np.floor(v.fwhm),np.floor(v.z/.5),v.dev]
    v['cellid']=v.groupby(keys).ngroup()
    v=v[v.groupby('cellid')['pop'].transform('nunique').eq(2)].copy()
    share={}
    for label,u in v.groupby('sample'):
        u=u.copy()
        w=1/u.groupby('cellid').sid.transform('size').to_numpy(float)
        a=u[['c','mag','e','n']].to_numpy()
        a[:,2:]=a[:,2:].clip(-400,400)
        x=demean(a,[pd.factorize(u.group)[0]],w)
        X=x[:,:2]
        Y=x[:,2:]
        N=X.T@(w[:,None]*X)
        if len(u)<60 or np.linalg.cond(N)>1e4:continue
        inv=np.linalg.inv(N)
        coef=inv@(X.T@(Y*w[:,None]))
        res=Y-X@coef
        q=(X@inv)[:,:,None]*res[:,None,:]*w[:,None,None]
        def cov(z):
            score=sums(pd.factorize(z)[0],q).reshape(pd.Series(z).nunique(),-1)
            return score.T@score
        V=cov(u.night)+cov(u.sid)
        share[label]=dict(n=len(u),sources=u.sid.nunique(),groups=u.group.nunique(),nights=u.night.nunique(),
            condition=np.linalg.cond(N),estimate=coef,cov=V,se=np.sqrt(np.diag(V)).reshape(2,2),
            support=np.percentile(a[:,:2],[10,50,90],axis=0),
            rank=np.linalg.matrix_rank(N))
    for pop,t in [('train','test'),('ref','held')]:
        if pop in share and t in share:
            tr,te=share[pop],share[t]
            te['after_own']=te['estimate']-tr['estimate']
            te['after_other']=te['estimate']-share['train' if pop=='ref' else 'ref']['estimate'] if ('train' if pop=='ref' else 'ref') in share else None
    return dict(colour=col,against='APO/r',pairs=share)

def residual(g):
    # Subtract the propagated trajectory of each star. Galaxy displacements are
    # referenced to its own first visit, common to the two bands.
    truth=g[['dxe','dxn']].to_numpy()
    isgal=g['sample'].isin(['ref','held'])
    truth[isgal.to_numpy()]=START.loc[g.loc[isgal,'sid']].to_numpy()
    return local(g,xy(g)-truth-component(g,MODEL)[0][:,0])

def worker(k):
    return contrasts(DATA,k)

def run():
    global DATA,START,EARLY,MODEL
    MODEL=read_summary(W/'model.json')['terms']
    if not (W/'static.json').exists():
        DATA=pd.read_parquet(GPATH,filters=[('sample','in',['train','ref','test','held'])])
        START=DATA.groupby('sid')[['cx','cy']].first()
        e=DATA[DATA.kind.eq('APO/r')].copy()
        e[['e','n']]=residual(e)
        EARLY=e.groupby('sid')[['e','n','mag']].median()
        with ProcessPoolExecutor(10,mp_context=get_context('fork')) as pool:
            z=dict(zip(PROX,pool.map(worker,PROX)))
        save_json(W/'static.json',clean(z))
    print('matched static',flush=True)
    print('done',flush=True)
if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run()
