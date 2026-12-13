"""Development only. Local east/north response and cluster-robust uncertainty."""
from .stellar_phot_v213 import (pd,np,os,B,W,CACHE,BASE,ID,A,GP,Path,read_summary,
    digest,save_json,ProcessPoolExecutor,get_context)
from .unified_model_v212 import clean

PROX={'APO/r':['ri','gr'],'DECam/u':['ug'],'DECam/g':['gr','gi'],'DECam/r':['gr','ri','gi'],
    'DECam/i':['ri','iz'],'DECam/z':['iz','zY','ri'],'DECam/Y':['zY','iz'],'DECam/VR':['gr','gi','ri'],
    '90Prime/g':['gr','gi'],'90Prime/r':['gr','ri'],'Mosaic3/z':['iz','zY']}
GPATH=W/'private_join.parquet'
def load():
    if GPATH.exists():
        return pd.read_parquet(GPATH)
    parts=[]
    for n in read_summary(W/'private_selection.json')['entries']:
        p=CACHE/(n+'.parquet')
        assert digest(p)==read_summary(p.with_suffix('.json'))['sha']
        f=pd.read_parquet(p)
        parts.append(f.drop(columns=['reference','reference_used','holdout_reference','mag_support','exposure_id','morphology',
            'zero_x','zero_y','quality_flags','dc','db','dm','p11','p12','geom','supported','valid','airmass'],errors='ignore'))
    f=pd.concat(parts,ignore_index=True)
    assert not f.detection_id.duplicated().any()
    g=f.groupby(ID,sort=False)
    f=f[(g.origin.transform('nunique')==1)&(g.component.transform('nunique')==1)&
        (g.maxgaia.transform('max')<=np.where(f['sample'].isin(['dev','test']),25,15))].copy()
    assert f[f.gid.fillna('').ne('')].groupby('gid')[ID].nunique().max()==1
    f['sid']=pd.factorize(f[ID])[0]
    f['mag']=np.nan
    f['mv']=np.nan
    for b in A:
        q=f.band.eq(b[1:])
        f.loc[q,['mag','mv']]=f.loc[q,[b,'v'+b[1:]]].to_numpy()
    f['sn']=1.0857/f.magnitude_error.where(f.magnitude_error.gt(0))
    f['sigma']=np.sqrt(2500+.5*(f.sigma_east_mas**2+f.sigma_north_mas**2))
    f['z']=np.hypot(f.ze,f.zn)
    f['prole']=np.where(f.pointlike,'point','galaxy')
    f['prole']=np.where(f['sample'].isin(['train','anchor','test','dev']),'point',f.prole)
    from .chromatic_decision_v29 import redshift
    z=redshift(B,f.loc[f['sample'].eq('QSO'),[ID,'sample','q']])
    f['redshift']=f[ID].map(z)
    print('support',f.groupby('sample').sid.agg(['size','nunique']),f.kind.value_counts(),flush=True)
    f.to_parquet(GPATH.with_suffix('.part'),compression='zstd',index=False)
    GPATH.with_suffix('.part').replace(GPATH)
    return f

def jac(f):
    return f[['a0','a1','a2','a3']].to_numpy(float).reshape(-1,2,2)

def xy(f,p='c'):
    return f[[p+'x',p+'y']].to_numpy(float)

def local(f,y):
    a=jac(f)
    return np.linalg.solve(a,y[:,:,None])[:,:,0]

def sums(i,x):
    return np.stack([np.bincount(i,weights=v) for v in x.reshape(len(i),-1).T],axis=1).reshape((-1,)+x.shape[1:])

def demean(x,ids,w):
    v=x.copy()
    for _ in range(14 if len(ids)>1 else 1):
        for i in ids:
            v-=(sums(i,v*w[:,None])/np.bincount(i,weights=w)[:,None])[i]
    return v

def proxy(g,col):
    if col=='SD':return g.obs_gi.where(g.chrom).to_numpy(float)
    return (g['B'+col[0]]-g['B'+col[1]]).to_numpy(float)

def basis(c,spec):
    a,b,d=spec['knots']
    x=c-spec['pivot']
    h=lambda t:np.maximum(t-b,0)
    if spec['form']=='saturate':return (x-h(c)+h(spec['pivot']))[:,None]
    if spec['form']=='linear':return x[:,None]
    if spec['form']=='hinge':other=h
    else:
        def other(u):
            p=lambda v:np.maximum(u-v,0)**3
            return (p(a)-(d-a)/(d-b)*p(b)+(b-a)/(d-b)*p(d))/(d-a)**2
    return np.column_stack((x,other(c)-other(spec['pivot'])))

def matrix(c,m,z,spec):
    cols=basis(c,spec)
    x=z[:,:,None]*cols[:,None,:]
    if spec['population']=='point':
        eye=np.eye(2)[None,:,:]
        x=np.concatenate((x,eye*(c-spec['pivot'])[:,None,None],eye*(m-spec['mp'])[:,None,None]),axis=2)
    return x

def estimate(g,spec):
    c=proxy(g,spec['colour'])
    m=g[spec['brightness']].to_numpy(float)
    z=g[['ze','zn']].to_numpy()
    ok=np.isfinite(c+z[:,0]+z[:,1]+m)&(abs(c)<5)&(m>12)&(m<27)
    f=g[ok]
    if len(f)<100 or f.night.nunique()<3 or f.sid.nunique()<35:return
    c,m,z=c[ok],m[ok],z[ok]
    q=np.percentile(c,[.5,15,50,73,95,99.5])
    if np.min(np.diff(q))<.003:return
    spec.update(pivot=q[2],mp=np.median(m),domain=[q[0],q[-1]],knots=q[[1,3,4]],m_domain=np.percentile(m,[.5,99.5]),
           n=len(f),stars=f.sid.nunique(),nights=f.night.nunique(),groups=f.group.nunique())
    X=matrix(c,m,z,spec)
    ids=[pd.factorize(f.group)[0]]
    y=xy(f)
    if spec['population']=='point':
        y-=f[['dxe','dxn']].to_numpy()
    else:
        ids.append(pd.factorize(f.sid)[0])
        y-=f.groupby('sid')[['cx','cy']].transform('first').to_numpy()
    y=local(f,y)
    arr=np.concatenate((X,y[:,:,None]),axis=2)
    sig=np.hypot(f.sigma.to_numpy(),f.maxgaia.to_numpy())
    w=sig**-2
    for _ in range(3):
        v=demean(arr.reshape(len(f),-1),ids,w).reshape(arr.shape)
        x,t=v[:,:,:-1],v[:,:,-1]
        normal=np.einsum('nik,nij,n->kj',x,x,w)
        cond=np.linalg.cond(normal)
        if cond>1e5 or np.min(np.diag(normal))<1e-6:return
        inv=np.linalg.inv(normal)
        beta=inv@np.einsum('nik,ni,n->k',x,t,w)
        residual=t-x@beta
        sc=np.einsum('nik,ni,n->nk',x,residual,w)
        w=np.minimum(1,6/(4+np.sum(residual**2,axis=1)/sig**2))/sig**2
    def meat(labels):
        a=sums(pd.factorize(labels)[0],sc)
        return a.T@a
    # Conservative sum of source and night cluster sandwiches (intersection not subtracted).
    cov=inv@(meat(f.night)+meat(f.sid))@inv
    spec.update(coef=beta,cov=cov,condition=cond,se=np.sqrt(np.diag(cov)))
    return spec

def evaluate(g,s,common=None):
    if s is None:return {}
    c=proxy(g,s['colour'])
    m=g[s['brightness']].to_numpy(float)
    z=g[['ze','zn']].to_numpy()
    good=(c>=s['domain'][0])&(c<=s['domain'][1])&np.isfinite(m+z.sum(axis=1))
    if common is not None:good &= common
    f=g[good]
    if len(f)<30:return dict(n=len(f))
    c,m,z=c[good],m[good],z[good]
    X=matrix(c,m,z,s)
    y=local(f,xy(f)-f[['dxe','dxn']].to_numpy())
    output=dict(n=len(f),sources=f.sid.nunique(),nights=f.night.nunique())
    # Residualize predictions too. No validation PM enters weights.
    Z=z*(c-s['pivot'])[:,None]
    x=np.column_stack((y,y-X@np.asarray(s['coef']),Z))
    v=demean(x,[pd.factorize(f.group)[0]],f.sigma.to_numpy()**-2)
    t=v[:,4:6];u=np.c_[-t[:,1],t[:,0]]
    for i,k in enumerate(['before','after']):
        r=v[:,2*i:2*i+2]
        output[k]=dict(p68=np.percentile(np.linalg.norm(r,axis=1),68),med=np.median(r,axis=0),
              parallel=(r.clip(-180,180)*t).sum()/max((t*t).sum(),1e-10),
              cross=(r.clip(-180,180)*u).sum()/max((u*u).sum(),1e-10))
    return output

def support_table(g):
    rows={}
    for label,a in g.groupby('sample'):
        f=a.drop_duplicates('sid')
        def profile(t):
            item=dict(n=len(t),noSDSS=int((~t.chrom).sum()),mag=int(t.mag.notna().sum()))
            for col in PROX[band]+['SD']:
                c=proxy(t,col)
                ok=np.isfinite(c)
                e=np.sqrt(t.p22 if col=='SD' else t['v'+col[0]]+t['v'+col[1]])
                item[col]=[int(ok.sum()),int((ok&~t.chrom).sum()),e[ok].median() if ok.any() else None,
                          np.percentile(c[ok],[5,95]) if ok.any() else None]
            return item
        rows[label]=dict(visits=len(a),nights=a.night.nunique(),groups=a.group.nunique(),sky=a.origin.nunique(),
           sources=profile(f),epochs=np.percentile(a.groupby('sid').size(),[10,50,90]),
           byMagnitude={str(lo):profile(f[f.r.between(lo,hi,inclusive='left')]) for lo,hi in [(15,21),(21,22),(22,23),(23,23.5)]},
           missingR=profile(f[f.r.isna()]),modes={k:profile(d) for k,d in f.groupby('mode')},
           r_minus_band=(f.r-f.mag).median() if (f.r-f.mag).notna().any() else None)
    return rows

def learn(kind):
    global band
    band=kind
    g=ALL[ALL.kind.eq(kind)]
    pop=support_table(g)
    tr=g[g['sample'].isin(['train','ref'])&g.nightfold.ne(0)&g.skyfold.ne(0)]
    dev=g[g['sample'].eq('dev')]
    trials=[]
    for col in PROX[kind]+['SD']:
        for form in ['linear','hinge','saturate','spline']:
            s=estimate(tr[tr['sample'].eq('train')],dict(population='point',form=form,colour=col,brightness='mag'))
            if s is None:continue
            s['dev']=evaluate(dev,s)
            s['night']=evaluate(dev[dev.nightfold.eq(0)],s)
            s['sky']=evaluate(dev[dev.skyfold.eq(0)],s)
            trials.append(s)
    common=np.ones(len(dev),bool)
    for s in trials:
        c=proxy(dev,s['colour'])
        common&=(c>=s['domain'][0])&(c<=s['domain'][1])
    for s in trials:s['paired']=evaluate(dev,s,common)
    def score(s):
        y=s['paired'] if s['paired'].get('n',0)>=80 else s['dev']
        if 'after' not in y:return np.inf
        def loss(x):return x['p68']+.15*(abs(x['parallel'])+abs(x['cross']))
        return loss(y['after'])-loss(y['before'])+(.35 if s['form']!='linear' else 0)
    candidates=[s for s in trials if s['colour']!='SD' and np.isfinite(score(s)) and
               (s['form']=='linear' or 'after' in s['night'])]
    best=min(candidates,key=score) if candidates else None
    col=best['colour'] if best else PROX[kind][0]
    gal=estimate(tr[tr['sample'].eq('ref')],dict(population='galaxy',form='linear',colour=col,brightness='mag'))
    alt=estimate(tr[tr['sample'].eq('train')],dict(population='point',form='linear',colour=col,brightness='r'))
    if alt:alt['dev']=evaluate(dev,alt)
    for s in [best,gal]:
        if s is None:continue
        sig=(abs(s['coef'])>=2*s['se'])&(s['nights']>=5)&(s['stars']>=100)
        if s is best:
            if score(s)>0:sig[:]=False
            if s['form'] in ('hinge','spline'):sig[:2]=sig[0]
        s['use']=sig
    if kind=='APO/r':
        both=best and gal and best['use'][0] and gal['use'][0] and best['coef'][0]*gal['coef'][0]>0
        if not both:
            if best:best['use'][:-4]=False
            if gal:gal['use'][:]=False
    print(kind,len(g),col,best and best['form'],best and best['use'],gal and gal['use'],flush=True)
    return dict(coverage=pop,point=best,galaxy=gal,uniform_r=alt,tests=trials)

def train():
    global ALL
    ALL=load()
    with ProcessPoolExecutor(11,mp_context=get_context('fork')) as pool:
        results=dict(zip(PROX,pool.map(learn,PROX)))
    save_json(W/'model.json',clean(dict(anchor=BASE,protocol=digest(Path('docs/protocol_v213.md')),
        data=digest(GPATH),scope=digest(W/'private_selection.json'),terms=results)))
if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    train()
