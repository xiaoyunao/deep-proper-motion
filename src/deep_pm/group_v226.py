"""Conditional field precision, signed foreground subtraction and transfer tests."""
from .verifycluster_v224 import _weights
from .science_v226 import *
from .cluster_v224 import weights_by
from .stellar_groups_v219 import _cluster_sample
from .stellar_cluster_v216 import RATIO
def conditional(a,w,external=False):
    sig=np.stack(a.response).reshape(-1,48,4)[:,:,[1,3]].astype(float)
    cov=variance(a)
    shared=sig.transpose(0,2,1)@sig/47
    ph=np.array(w).reshape(-1,len(a))
    def prop(v):
        return np.einsum('kn,nij->kij',ph**2,v)
    q=np.einsum('kn,ndi->kdi',ph,sig)
    sys=q.transpose(0,2,1)@q/47
    i=prop(cov-shared)
    extra=prop(np.stack(a.external).reshape(-1,2,2)) if external else 0
    full=sys+i+extra
    err=np.sqrt(np.diagonal(full,axis1=1,axis2=2))
    return dict(n=len(a),ind=i,common=sys,external=extra,full=full,se=err,rho=full[:,0,1]/err.prod(1))
def cluster(a,v,z):
    cl=a[a.use.eq('cluster')].copy()
    orig=pd.read_parquet(W/'private_cluster_check.parquet').set_index('physical_id').loc[cl.physical_id]
    for col in ['on','faint','stratum']:cl[col]=orig[col].values
    assert cl.groupby(['on','faint']).size().tolist()==[29,60,819,701]
    u=v[v.use.eq('cluster')].copy()
    sd=u[u.kind.eq('APO/r')]
    cl['scan']=cl.sid.map(sd.groupby('sid').group.first())
    cl['seeing']=np.floor(cl.sid.map(u.groupby('sid').fwhm.median())*2)
    cl['colour']=np.floor(cl.obs_gi/.5)
    weights=_weights(cl)
    ref=np.array([-5.336,-.809])
    def result(row):
        if row is None:return None
        t,bl,fa=row
        w=np.array([bl,fa,fa-bl])
        truth=w@pm(t)
        return dict(motion=truth,bias=truth[:2]-ref,after=truth[:2]-ref-z,matched_J=w@jpm(t),neff=1/(w*w).sum(1),
                   conditional=conditional(t,w),empirical=[stat(pm(t[t.faint==flag])) for flag in [False,True]])
    out=dict(reference=ref,ratio=RATIO,counts=cl.groupby(['on','faint']).size().to_dict())
    for name,b in weights.items():
        out[name]=result((cl,*b))
    out['side']=result(_cluster_sample(cl[~cl.on].assign(on=True),'raw'))
    cols=['stratum','scan','colour','seeing']
    out['balance']=[result(weights_by(cl[cl.on],cols[:i])) for i in range(1,5)]
    out['bg_range']=[result(_cluster_sample(cl,'background',RATIO*x)) for x in (.5,1.5)]
    # Delete the most common physical run and keep all remaining observations.
    g=u.reset_index(drop=True)
    run=g.group.str.rsplit(':',n=1).str[0].where(g.kind.eq('APO/r'),'')
    unit=run[run!=''].value_counts().index[0]
    keep=run.ne(unit).values
    early=g.kind.eq('APO/r').values
    center,_,args,*_=panels(g,True)
    y,t,c,j,n,p=args
    c=calibrate(c,j,g.kind.to_numpy(),LAW)
    alt={}
    for sid,idx in g.groupby('sid').indices.items():
        r=idx[keep[idx]]
        if len(r)<2 or not early[r].any() or early[r].all() or np.ptp(t[r])<=0:continue
        model=fit_vector_motion(y[r],t[r],c[r],2015.5)
        alt[sid]=icrs_motion(*model.coeff,center)['pm_icrs_masyr']
    a=cl[cl.sid.isin(alt)]
    out['lost']=cl[~cl.sid.isin(alt)].groupby(['on','faint']).size().to_dict()
    keep=_cluster_sample(a,'matched')
    if keep is not None:
        t,b,f=keep
        out['survivors']=dict(n=len(t),before=np.stack([b,f])@pm(t),after=np.stack([b,f])@np.stack(t.sid.map(alt)))
    x=out['matched1']['motion']
    out['pass_e']=abs(x[:2,0]-ref[0])<1
    out['pass_N']=abs(x[2,1])<.5
    assert abs((x[1]-z-x[0]+z-x[2])).max()<1e-9
    return out
def fieldcurve(g,x):
    y=g[['origin','physical_id']].copy()
    y['x'],y['y']=x.T
    y['order']=pd.util.hash_pandas_object(y.physical_id,index=False)
    v=[q[['x','y']].values for _,q in y.sort_values('order').groupby('origin') if len(q)>=5]
    rows={}
    for n in (5,10,20):
        for threshold in [n,20]:
            vals=[b[:n] for b in v if len(b)>=threshold]
            if not vals:continue
            z=np.array(vals)
            m=z.mean(1)
            h=n//2
            r=(z[:,:h].mean(1)-z[:,h:].mean(1))*np.sqrt(h*(n-h))/n
            rows[n,threshold]=dict(nfield=len(m),mean=m.mean(0),rms=rms(m),split=rms(r),
                excess2=rms(m)**2-rms(r)**2,axis=(m*m-r*r).mean(0))
    return rows
def groupsummary(a,x,y,z):
    frame=a.reset_index(drop=True).copy()
    frame['coarse']=hp.ang2pix(8,frame.ra_deg,frame.dec_deg,lonlat=True)
    k=cells(frame,x,y,a.origin,5,False)
    out=dict(n=len(a),map=k[['jx','jy','tx','ty','n']].values,spatial=sky(k,z),fields=fieldcurve(frame,y))
    if len(k)>=5:
        t=k[['tx','ty']].values
        lev,bag=spatial_blocks(k.rename(columns={'block':'coarse'}))
        m=bag[:,lev.get_indexer(k.block)]
        def r(x):return np.sqrt(m@(norm(x)**2)/m.sum(1))
        out['improve']=ci(r(t)-r(t-z))
    arr=[]
    for _,v in a.groupby('origin'):
        if len(v)<5:continue
        q=conditional(v,np.ones(len(v))/len(v),True)
        arr.append([len(v),*q['se'][0],*np.diag(q['common'][0]),*np.diag(q['ind'][0]),*np.diag(q['external'][0])])
    if arr:out['conditional_median']=np.median(arr,0)
    return out
def validate(a,z):
    tag=pd.read_parquet(A/'private_gaia_predictions.parquet')
    gaia=a[a.use.eq('gaia')]
    old745=gaia[gaia.physical_id.isin(tag.physical_id[tag.local])]
    assert len(old745)==745
    res={}
    for name,g in [('Gaia',gaia),('Gaia745',old745)]+[(name,a[a.use.eq(name)]) for name in ('HLC','GPS1+','held','validate')]:
        q=g[['xe','xn']].values
        v=variance(g)+np.stack(g.external).reshape(-1,2,2)
        x=jpm(g)
        d=z if name!='held' else np.zeros(2)
        rows={'field':groupsummary(g,x,q,d)}
        for label,mask in [('all',np.ones(len(g),bool))]+[(str(m),g.r.between(m,m+1,inclusive='left').values) for m in [21,22]]:
            if sum(mask)<5:continue
            rows[label]=dict(n=int(sum(mask)),blocks=g[mask].origin.nunique(),J=stat(x[mask]),T=stat(q[mask],v[mask]),
                minus=stat(q[mask]-d),ground=stat(pm(g[mask])))
        res[name]=rows
    return res

def injections(f,coef):
    choices=f[(f.stage=='stars')&(f.mag>=21)].sort_values('physical_id').groupby(['fold','mag']).head(45)
    g=inputs(choices)
    rows=[]
    for k,v in g.groupby('component'):
        center,_,args,*_=panels(v,False)
        y,t,c,j,_,_=args
        c=calibrate(c,j,v.kind.to_numpy(),coef)
        for pid,ix in v.groupby('physical_id').indices.items():
            grad=8*(v.ra_deg.iloc[ix[0]]%1-.5)
            start=icrs_motion(*fit_vector_motion(y[ix],t[ix],c[ix],2015.5).coeff,center)['pm_icrs_masyr']
            for tag,h in [('unmoved',[0.,0.]),('plus',[5.,5.]),('minus',[-5.,-5.]),('gradient',[grad,-grad]),('bulk',[2.,-3.])]:
                perturbed=y[ix]+(j[ix]@h)*(t[ix]-2015.5)[:,None]
                state=fit_vector_motion(perturbed,t[ix],c[ix],2015.5)
                pm1=icrs_motion(*state.coeff,center)['pm_icrs_masyr']
                rows.append([tag,*h,*(pm1-start)])
    r={}
    for key,a in pd.DataFrame(rows,columns=list('kxyuv')).groupby('k'):
        h=a[['x','y']].values
        o=a[['u','v']].values
        r[key]=dict(n=len(a),factor=(h*o).sum(0)/(h*h).sum(0) if key!='unmoved' else None,
            max=abs(o-h).max(0),bias=np.mean(o-h,0))
    return r
def repeat(f):
    # Reuse whole-run, physical-night and split predictions. Do not average PM differences across paths.
    out={}
    def one(path,g):
        a=readfit(path,'splits').merge(g,on='physical_id')
        h=readfit(path,'held').merge(g,on='physical_id')
        ans={}
        for (i,b),v in a.groupby(['half','method']):
            if len(v)<5:continue
            x=v[['de','dn']].values
            r=stat(x,cov2(v.ve,v.vn,v.en))
            r.update(stars=v.physical_id.nunique(),blocks=v.origin.nunique(),span=v[['span1','span2']].median().values)
            if b=='single':
                z=v[v.role.isin(['test','validate'])]
                if len(z)>5:
                    r['qso_one']=stat(z[['a','b']]);r['qso_many']=stat(z[['a','b']].values-z[['de','dn']].values)
            ans[str(i)+'/'+b]=r
        for (i,b),v in h.groupby(['half','side']):
            if len(v)>=5:ans[str(i)+'/'+('night' if b else 'run')]=holdstats(v)
        for (band,b),v in h.groupby(['kind',h['count'].ge(2)]):
            if len(v)>=5:ans[str(band)+'/'+str(b)]=holdstats(v)
        return ans
    for path in ['learn','baseline','candidate']:
        u=f[f.stage.eq('learn' if path=='learn' else 'decide')]
        for tag,t in u.groupby('role'):
            out[path+'/'+tag]=one(DEV/path,t)
    return out
def support(f):
    data=[];rows=[];units=[]
    for d in parts():
        g=readfit(solution(d),'ground')
        q=readfit(solution(d),'influence')
        a=pd.read_parquet(d/'visits.parquet',columns=['night','exposure_id','detection_id','survey','group','kind','physical_id'])
        assert q.detection_id.equals(a.detection_id) or set(q.detection_id)==set(a.detection_id)
        a=a.merge(q,on='detection_id',validate='one_to_one')
        units.append(a[['night','exposure_id','survey','group','physical_id']].drop_duplicates())
        for name,v in a.groupby('survey'):
            h=v.de.gt(0)
            rows.append(dict(shard=d.name,side=name,n=len(h),active=h.sum(),p=np.percentile(np.hypot(v.e,v.n),[10,50,90]),night_missing=v.night.isna().sum(),
                support=np.percentile(v.neff,[10,50,90]),largest=np.percentile(v.largest,[50,95,100])))
        v=g[['physical_id','early','active_s','active_n','nfit','lever','baseline','runs','nights','numeric','rho','neff']].copy()
        parts0=np.stack(g.parts).reshape(-1,5,4,4)
        C=np.stack(g['cov']).reshape(-1,4,4)
        assert np.max(abs(parts0.sum(1)-C)/np.maximum(abs(C),1))<1.e-5
        for l,col in enumerate(['sdss','nsc','floor','common','phot']):
            v[col]=np.diagonal(parts0[:,l],axis1=1,axis2=2)[:,[1,3]].sum(1)
        data.append(v)
    a=pd.concat(units,ignore_index=True)
    q=tagged(pd.concat(data),f)
    s=a.survey.eq('SDSS')
    x=(q.active_s>0)&(q.active_n>0)
    y=(q.active_s+q.active_n)==q.nfit
    v=~(q.active_s+q.active_n).gt(0)
    fields=['sdss','nsc','floor','common','phot','lever','neff','baseline','runs','nights','early','nfit','numeric','rho']
    groups={}
    for key,u in q.groupby(['half',q.runs>1]):
        groups[key]=dict(n=len(u),areas=u.origin.nunique(),double=((u.runs>1)&(u.nights>1)).sum(),p=u[fields].quantile([.1,.5,.9]).values)
    u=q.assign(rows=1,dual=x.astype(int),fallback=(~y).astype(int))
    return dict(n=len(q),days=a.night.nunique(),sdss=a[s].exposure_id.nunique(),scan_group=a[s].group.nunique(),
      nsc=a[~s].exposure_id.nunique(),night=a[~s].night.nunique(),columns=fields,fully=y.sum(),dual=x.sum(),none=v.sum(),detail=rows,
      group=groups,source=q.groupby(['role','stage']).size().to_dict(),cells=u.groupby('cell')[['rows','dual','fallback']].sum().reset_index().values)
def main():
    global LAW
    base()
    info=read_summary(P/'error.json')
    LAW=info['law'] if info['W']=='W1' else {}
    z=np.load(D/'cal.npz')['z']
    a=readfit(HIST/read_summary(P/'lock.json')['history'],'ground')
    v=pd.read_parquet(HIST/'panel.parquet')
    x=cluster(a,v,z)
    seal('cluster',x)
    y=validate(a,z)
    seal('stars',y)
    f=locked()
    r=injections(f,LAW)
    seal('injection',r)
    if not (P/'repeat.json').exists():seal('repeat',repeat(f))
    if not (P/'coverage.json').exists():seal('coverage',support(f))
    from .fields_v226 import diagnostics
    if not (P/'diagnostics.json').exists():diagnostics(f)
    # Stellar absolute evidence does not follow from shared SDSS or a bright Gaia control.
    test=read_summary(P/'test.json')
    seal('decision',dict(method='T',W=info['W'],E=info['E'],z=z,qso_pass=test['shift_pass'],applied=False,
         stellar_transfer=False,reason='No matched faint independent absolute stellar fields; retain galaxy frame',
         inputs={p.stem:digest(p) for p in sorted(P.glob('*.json')) if p.stem not in ['decision','ledger','audit','manifest']}))
if __name__=='__main__':main()
