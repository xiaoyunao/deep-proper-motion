"""Train and validate only with historical development data."""
from .stellar_model_v213 import (GPATH,PROX,W,pd,np,jac,xy,local,demean,estimate,sums,
    proxy,read_summary,save_json,clean,digest,Path,os,ProcessPoolExecutor,get_context)
from .stellar_frames_v213 import factors,component
from .stellar_replay_v214 import V
from copy import deepcopy
def cross(f):
    # Native mixed-system colour (90Prime r minus Mosaic z). Never alter the original instrument photometry.
    r=f[f.kind.eq('90Prime/r')].drop_duplicates('sid').set_index('sid')
    z=f[f.kind.eq('Mosaic3/z')].drop_duplicates('sid').set_index('sid')
    return r[['Br','vr']].join(z[['Bz','vz']],how='inner').dropna()
def add_cross(f):
    x=cross(f)
    q=f.kind.eq('Mosaic3/z')&f.sid.isin(x.index)
    for k in ['Br','vr']:f.loc[q,k]=f.loc[q,'sid'].map(x[k])
    return len(x)
def masked(g,s,part):
    d=deepcopy(s)
    if part in ['off','half','D','DL']:
        d['use']=[part!='off']*(len(s['coef'])-4)+[part=='DL']*2+[False]*2
    if part=='half':d['coef']=np.array(d['coef'])*.5
    return factors(g,d)[0]@np.asarray(d['coef'])
def devcheck(g,s):
    c=proxy(g,s['colour'])
    ok=np.isfinite(c+g.ze+g.zn)&(c>=s['domain'][0])&(c<=s['domain'][1])
    g=g[ok]
    if len(g)<30:return {}
    z=g[['ze','zn']].to_numpy()*(c[ok]-s['pivot'])[:,None]
    y=local(g,xy(g)-g[['dxe','dxn']].to_numpy())
    parts=['off','half','D','DL','deployed']
    arr=np.column_stack([z]+[y-masked(g,s,k) for k in parts])
    w=g.sigma.to_numpy()**-2
    v=demean(arr,[pd.factorize(g.group)[0]],w)
    t=v[:,:2]
    u=np.c_[-t[:,1],t[:,0]]
    out=dict(n=len(g),night=g.night.nunique(),groups=g.group.nunique(),stars=g.sid.nunique())
    for i,k in enumerate(parts):
        r=v[:,2+2*i:4+2*i]
        out[k]=[np.percentile(np.linalg.norm(r,axis=1),68)]+[(r.clip(-180,180)*p).sum()/max(1e-10,(t*t).sum()) for p in [t,u]]
    return out
def term(k):
    f=ALL[ALL.kind.eq(k)]
    a=f[f['sample'].eq('train')&f.nightfold.ne(0)&f.skyfold.ne(0)]
    b=f[f['sample'].eq('dev')]
    base=OLD[k]
    trials=[deepcopy(x) for x in base['tests'] if x['colour']!='SD']
    if k=='Mosaic3/z':
        for form in ['linear','hinge','saturate','spline']:
            s=estimate(a,dict(population='point',form=form,colour='rz',brightness='mag'))
            if s:trials.append(s)
    tests=[]
    for s in trials:
        s['use']=list(abs(np.array(s['coef']))>=2*np.array(s['se']))
        if len(s['use'])>5:s['use'][1]=s['use'][0]
        tests.append(dict(s=s,all=devcheck(b,s),night=devcheck(b[b.nightfold.eq(0)],s),
                          sky=devcheck(b[b.skyfold.eq(0)],s)))
    point=deepcopy(base['point'])
    best=None
    for t in tests:
        s=t['s']
        if point and (s['form']!=point['form'] or s['colour']!=point['colour']):continue
        if not point and s['form']!='linear':continue
        if not s['use'][0] or s['nights']<5 or s['stars']<100:continue
        for opt in ['half','D']:
            if all(v.get('night',0)>=5 and abs(v[opt][1])+1<abs(v['off'][1]) and
                    abs(v[opt][2])<abs(v['off'][2])+3 and v[opt][0]<1.02*v['off'][0]
                    for v in [t['all'],t['sky'],t['night']]):
                loss=abs(t['all'][opt][1])
                if not best or loss<best[0]:best=(loss,s,opt)
    reason='historical'
    if (not point or not point['use'][0]) and best:
        _,s,opt=best
        point=deepcopy(s)
        point['use']=[True]*(len(s['coef'])-4)+([False]*4 if not base['point'] else base['point']['use'][-4:])
        scale=np.array(([.5 if opt=='half' else 1.]*(len(s['coef'])-4))+[1.]*4)
        point['coef']=np.asarray(s['coef'])*scale
        point['cov']=np.asarray(s['cov'])*np.outer(scale,scale)
        reason=opt
    elif not point or not point['use'][0]:reason='unsupported_or_nontransfer'
    return dict(point=point,galaxy=base['galaxy'],tests=tests,reason=reason,
          actual=devcheck(b,point) if point else {})
def differential(f,terms):
    # Frame difference on repeated same-band galaxies, after subtracting Gaia group residuals.
    a=f[f['sample'].eq('anchor')].copy()
    g=f[f['sample'].isin(['ref','held'])].copy()
    a[['x0','y0']]=xy(a)-a[['dxe','dxn']].to_numpy()-component(a,terms)[0].sum(1)
    by=a.groupby('group')
    z=by[['x0','y0']].median()
    z=z[by.sid.nunique()>=5]
    g=g[g.group.isin(z.index)]
    if len(g)<80:return {}
    y=xy(g)-component(g,terms)[0].sum(1)-z.loc[g.group].to_numpy()
    y-=g.groupby('sid')[['cx','cy']].transform('first').to_numpy()
    y=local(g,y)
    v=g[['ze','zn']].to_numpy()
    result={}
    for name,q in [('learn',(g['sample']=='ref')&(g.nightfold!=0)&(g.skyfold!=0)),('held',g['sample']=='held'),('night',(g['sample']=='ref')&(g.nightfold==0))]:
        b=g[q]
        if len(b)<50:continue
        code=pd.factorize(b.sid)[0]
        arr=demean(np.c_[y[q],v[q]],[code],b.sigma.to_numpy()**-2)
        r=arr[:,:2].clip(-200,200)
        t=arr[:,2:]
        den=(t*t).sum()
        if den<1e-5:continue
        gamma=(r*t).sum()/den
        sc=((r-t*gamma)*t).sum(1)/den
        se=np.sqrt(sum(np.square(np.bincount(pd.factorize(l)[0],weights=sc)).sum() for l in (b.sid,b.night,b.origin)))
        result[name]=dict(n=len(b),groups=b.group.nunique(),night=b.night.nunique(),power=den,gamma=gamma,
            orthogonal=(r*np.c_[-t[:,1],t[:,0]]).sum()/den,se=se,rank=2,singular=np.sqrt(den))
    return result
def gamma(k):
    return differential(REF[REF.kind==k],NEW)
def run():
    global ALL,OLD,NEW,REF
    OLD=read_summary(W/'model.json')['terms']
    ALL=pd.read_parquet(GPATH,filters=[('sample','in',['train','dev'])])
    overlap=add_cross(ALL)
    with ProcessPoolExecutor(11,mp_context=get_context('fork')) as p:
        NEW=dict(zip(PROX,p.map(term,PROX)))
    del ALL
    REF=pd.read_parquet(GPATH,filters=[('sample','in',['ref','held','anchor'])])
    add_cross(REF)
    with ProcessPoolExecutor(10,mp_context=get_context('fork')) as p:
        gam=dict(zip(PROX,p.map(gamma,PROX)))
    for k,d in gam.items():
        a=d.get('learn',{})
        b=d.get('night',{})
        d['enabled']=bool(a.get('night',0)>=5 and b.get('night',0)>=5 and abs(a['gamma'])>2*a['se'] and
               abs(b['gamma']-a['gamma'])<abs(b['gamma']) and abs(a['gamma'])<100)
    save_json(V/'terms.json',clean(dict(terms=NEW,gamma=gam,cross=overlap,training=digest(GPATH),
        protocol=digest(Path('docs/protocol_v214.md')))))
if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run()
