"""Paired changes from fixed whole tracks, no fitting or feedback into production."""
from .stellar_factorial_v215 import (O,B,V,BASE,pd,np,os,read_summary,save_json,digest,Path,
    ProcessPoolExecutor,get_context,clean)
from .stellar_score_v213 import metrics
from .stellar_model_v213 import demean
MODES='JILKRSGXY'
PAIRS=['JL','LR','JI','LK','RS','XG','YX','JG','JS','RY']
def arrays(g,modes):
    y=g[[m+x for m in modes for x in 'en']].to_numpy(float).reshape(len(g),len(modes),2)
    e=g[[m+'s'+x for m in modes for x in 'en']].to_numpy(float).reshape(y.shape)
    if g['sample'].iat[0] in ('GPS1+','HLC'):
        y-=g[['other_e','other_n']].to_numpy()[:,None,:]
        e=np.hypot(e,g[['error_e','error_n']].to_numpy()[:,None,:])
    assert np.isfinite(y).all()
    return y,e

def compare(y,e,pairs):
    med=np.abs(np.median(y,axis=0))
    r=np.linalg.norm(y,axis=2)
    p=np.percentile(r,68,axis=0)
    tail=(r>20).mean(0)
    cov=np.abs((abs(y)<=e).mean(0)-.6827)
    a,b=pairs.T
    return np.c_[med[b]-med[a],100*(p[b]/p[a]-1),100*(tail[b]-tail[a]),100*(cov[b]-cov[a]),med[b]]

def summary(g,modes,boot=False):
    out={'n':len(g)}
    if len(g)<10:return out
    y,e=arrays(g,modes)
    out.update(i=int((g.iuse>0).sum()),observed=int((g.iobs>0).sum()),new_pair=int(g.newpair.sum()),
               new_night=int((g.sky_i>0).sum()),new_group=int((g.group_i>0).sum()))
    for j,m in enumerate(modes):
        st=metrics(y[:,j],e[:,j] if m!='P' else None)
        z=pd.DataFrame(y[:,j]).groupby(g.origin.to_numpy())
        a=z.median()[z.size()>=15].to_numpy()
        st.update(cells=len(a),field=np.sqrt(np.mean(np.sum(a*a,axis=1))) if len(a) else None,
                  spatial=np.std(a,axis=0) if len(a)>1 else None)
        if m=='J' and g['sample'].iat[0]!='held':
            orig=g[['jsee','jsen']].to_numpy(float)
            if g['sample'].iat[0] in ('GPS1+','HLC'):orig=np.hypot(orig,g[['error_e','error_n']].to_numpy())
            if g['sample'].iat[0]!='test':st['published_coverage']=metrics(y[:,j],orig).get('coverage')
        out[m]=st
    names=[a+b for a,b in PAIRS if a in modes and b in modes]
    if not names:return out
    ix=np.array([[modes.index(m) for m in pair] for pair in names])
    out['paired']=dict(zip(names,compare(y,e,ix)))
    out['delta_p68']={name:np.percentile(np.linalg.norm(y[:,j]-y[:,i],axis=1),68) for name,(i,j) in zip(names,ix)}
    for col in ['origin','early','late']:
        parts=list(g.groupby(col,dropna=False).indices.values())
        out[col]=len(parts)
        if not boot or len(parts)<5:continue
        rng=np.random.default_rng(215)
        res=[]
        for _ in range(240):
            take=np.concatenate([parts[i] for i in rng.integers(len(parts),size=len(parts))])
            res.append(compare(y[take],e[take],ix))
        out['ci_'+col]=dict(zip(names,np.percentile(res,[2.5,97.5],axis=0).transpose(1,0,2)))
    return out

def task(t):
    label,low=t
    g=TABLE[TABLE['sample']==label]
    joint=g.joint&g.zone.eq(3)&g['mode'].astype('string').str.startswith('joint',na=False)
    if label=='held':joint=g.joint&g.span.ge(1)
    if low:
        band=g.r.between(low,min(low+1,23.5),inclusive='left')
        g=g[band];joint=joint[band]
    b=g[joint]
    a=b[b.strict]
    key=label+'_'+str(low)
    boot=low in (21,22) or (label in ('test','held') and not low)
    result={'pool':summary(b,'JI'),'all':summary(a,MODES,boot),'i':summary(a[a.iuse>0],MODES,boot),
        'stable':summary(a[a.stable],MODES),'new':summary(a[a.sky_i>0],MODES),'newpair':summary(a[a.newpair],MODES),
        'no_i':summary(a[a.iuse==0],MODES),'thin':summary(a[a.thin],'JLP'),
        'multi':summary(a[a['mode']=='joint_multi_epoch'],MODES)}
    if not low:
        result['by_mode']={k:summary(h,MODES) for k,h in g[g.strict].groupby('mode')}
        result['outside']=summary(g[~joint&g.strict],MODES)
        result['delta']={}
        for sub,b in [('all',a),('use',a[a.iuse>0])]:
            if len(b)<100:continue
            z,_=arrays(b,MODES)
            delta=np.stack([np.linalg.norm(z[:,MODES.index(m)]-z[:,MODES.index(k)],axis=1) for k,m in PAIRS],axis=1)
            edges=np.geomspace(.0001,5,121)
            result['delta'][sub]=dict(n=len(b),r=edges,cdf=np.stack([np.searchsorted(np.sort(x),edges,side='right')/len(b) for x in delta.T]))
        result['mag']=[]
        for l in np.arange(16,23.5,.5):
            t=a[a.plotmag.between(l,l+.5,inclusive='left')]
            if len(t)>=20:
                z=dict(mid=l+.25,n=len(t))
                y,_=arrays(t,MODES)
                z['p68']=np.percentile(np.linalg.norm(y,axis=2),68,axis=0)
                z['pct']=np.percentile(y,[16,50,84],axis=0)
                result['mag'].append(z)
    print(key,len(a),flush=True)
    return key,result

def direction(p):
    # Remove persistent QSO positions within source and per-exposure intercepts.
    if not len(p):return dict(n=0)
    test=p['sample'].iat[0]=='test'
    if not test:p=p[p.groupby('sid').sid.transform('size')>=2]
    out=dict(n=len(p),groups=p.group.nunique(),sources=p.sid.nunique(),nights=p.night.nunique())
    if len(p)<30:return out
    z=p[['ze','zn']].to_numpy()
    modes='JILKRSG'
    a=z*(p.iz.to_numpy()-p.iz.median())[:,None]
    y=p[[m+x for m in modes for x in 'en']].to_numpy()
    factors=[pd.factorize(p.group)[0]]
    if not test:factors.insert(0,pd.factorize(p.sid)[0])
    d=demean(np.c_[a,y],factors,np.ones(len(p)))
    x=d[:,:2];r=d[:,2:].reshape(len(p),-1,2)
    def slope(t):
        u=x[t]
        if (u*u).sum()<1e-6:return np.full((len(modes),2),np.nan)
        return np.stack([np.einsum('nki,ni->k',r[t].clip(-180,180),b)/(u*u).sum() for b in [u,np.c_[-u[:,1],u[:,0]]]],axis=1)
    out.update(slope=slope(np.arange(len(x))),modes=modes)
    for col in ['night','origin']:
        parts=list(p.groupby(col).indices.values())
        if len(parts)<5:continue
        rng=np.random.default_rng(215)
        t=np.stack([slope(np.concatenate([parts[i] for i in rng.integers(len(parts),size=len(parts))])) for _ in range(240)])
        out['ci_'+col]=np.nanpercentile(t,[2.5,97.5],axis=0)
        out['gain_'+col]=np.nanpercentile(abs(t[:,1,0])-abs(t[:,0,0]),[2.5,97.5])
    if test:
        scaled=np.linalg.norm(z,axis=1)
        u=z/np.maximum(scaled[:,None],1.e-6)
        out['trends']=[]
        along=np.einsum('nmi,ni->nm',r,u)
        xe=np.linspace(-.055,.695,76)
        ye=np.linspace(-100,100,101)
        out['density']=dict(x=xe,y=ye,counts=[np.histogram2d(p.iz,along[:,j],bins=(xe,ye))[0].astype(int) for j in (0,1)])
        for l in np.arange(-.05,.65,.07):
            ix=p.iz.between(l,l+.07,inclusive='left').to_numpy()
            if ix.sum()<20:continue
            along=np.einsum('nmi,ni->nm',r[ix],u[ix])
            out['trends'].append(dict(mid=l+.035,n=ix.sum(),pct=np.percentile(along,[16,50,84],axis=0)))
    return out

def run():
    global TABLE
    assert os.getenv('SLURM_JOB_ID') and digest(B/'v2.12/release.json')==BASE
    sig=read_summary(O/'factorial.json')
    assert all(digest(O/('private_'+k+'.parquet'))==s for k,s in sig['tables'].items())
    TABLE=pd.read_parquet(O/'private_motion.parquet')
    tasks=[(k,l) for k in ['QSO','test','held','HLC','GPS1+'] for l in ([0,21,22,23] if k not in ('test','held') else [0])]
    with ProcessPoolExecutor(16,mp_context=get_context('fork')) as pool:
        result=dict(pool.map(task,tasks))
    pos=pd.read_parquet(O/'private_position.parquet')
    directions={}
    # Only stellar absolute positions here. QSO use the same-source
    # operator and the independently centered cache in stellar_control_v215.
    for k,g in pos[pos.strict&pos['sample'].eq('test')].groupby('sample'):
        directions[k]=direction(g)
        directions[k+'_new']=direction(g[g.newnight])
    save_json(O/'science.json',clean(dict(models=MODES,comparisons=PAIRS,fit=digest(O/'factorial.json'),
          code=digest(Path(__file__)),results=result,direction=directions)))
if __name__=='__main__':run()
