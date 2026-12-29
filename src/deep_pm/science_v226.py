"""Single opening of signed test. Conditional intervals keep control and test in the same sky resamples."""
from .calibrate_v226 import *
from .metrics_v226 import *
def pm(a):return a[['E','N']].to_numpy()
def jpm(a):return a[['jE','jN']].to_numpy()
def variance(a):
    return cov2(a.ve,a.vn,a.en)
def contrasts(x,y):
    return dict(tail_in=int(((norm(x)<=20)&(norm(y)>20)).sum()),tail_out=int(((norm(x)>20)&(norm(y)<=20)).sum()))
def trend(a,x):
    ok=np.isfinite(a.obs_gi.values)
    X=np.column_stack([np.ones(len(a)),a.r.values-22,a.obs_gi.values-.7])[ok]
    if len(X)<10 or np.linalg.matrix_rank(X)<3:return None
    return np.linalg.lstsq(X,x[ok],rcond=None)[0][1:]
def score(a,z,cz,shared,shift=True):
    x=pm(a);j=jpm(a);w0=a[['bE','bN']].values
    if len(a)<3:return dict(n=len(a))
    V=variance(a)
    r=dict(n=len(a),blocks=a.coarse.nunique(),origins=a.origin.nunique(),missing=int(a.obs_gi.isna().sum()),
      J=stat(j),T0=stat(w0),T=stat(x,V),slopes=trend(a,x),**contrasts(j,x))
    if shift:
        y=x-z
        u=np.stack(a.response).reshape(-1,48,4)[:,:,[1,3]]
        cross=np.einsum('ndi,dj->nij',u,shared-shared.mean(0))/47
        # Conditional cross term because true catalogue errors are not independently observed.
        W=V+cz-cross-cross.transpose(0,2,1)
        r.update(minus=stat(y,W),after=contrasts(x,y),diag_cross=np.mean(cross,axis=0))
        np.testing.assert_allclose(r['minus']['nmad'],r['T']['nmad'],atol=1e-9)
        assert abs(r['T']['centered']-r['minus']['centered'])<1.e-8
        if r['slopes'] is not None:np.testing.assert_allclose(trend(a,y),r['slopes'],atol=1e-9)
    return r

def cells(a,x,y,label,minn=10,median=True):
    g=pd.DataFrame(dict(jx=x[:,0],jy=x[:,1],tx=y[:,0],ty=y[:,1],block=a.coarse.to_numpy()))
    h=g.groupby(np.asarray(label))
    k=h[['jx','jy','tx','ty']].median() if median else h[['jx','jy','tx','ty']].mean()
    k['n']=h.size()
    k['block']=h.block.first()
    return k[k.n>=minn]
def rms(x):
    return np.sqrt(np.mean(np.sum(x*x,axis=-1),axis=-1))
def sky(k,z):
    if not len(k):return dict(n=0)
    x=k[['jx','jy']].to_numpy()
    y=k[['tx','ty']].to_numpy()
    return dict(n=int(k.n.sum()),cells=len(k),J=rms(x),T=rms(y),minus=rms(y-z),mean=y.mean(0),
        lower=rms(y-y.mean(0)),better=int((norm(y)<norm(x)).sum()),
        max_constant_squared=rms(y)**2-norm(y.mean(0)[None,:])[0]**2)
def interval(a,z,b,levels,bag):
    # Reuse sorted ranks for all bootstrap samples. b is the matching control re-estimate.
    rows=levels.get_indexer(a.coarse)
    n=np.bincount(rows,minlength=len(levels))
    x=pm(a);j=jpm(a)
    C=np.stack([bootquant(o,rows,bag) for o in x.T],axis=1)
    J=np.stack([bootquant(o,rows,bag) for o in j.T],axis=1)
    p=bootquant(norm(x),rows,bag,p=.68)
    pj=bootquant(norm(j),rows,bag,p=.68)
    def tail(X):
        return (bag@np.bincount(rows,weights=(norm(X)>20),minlength=len(levels)))/np.maximum(1,bag@n)
    t=tail(x);tj=tail(j)
    p1=[];t1=[]
    for k,u in enumerate(b):
        w=bag[k,rows]
        d=norm(x-u)
        p1.append(quant(d,w,.68));t1.append(w@(d>20)/max(1,w.sum()))
    h=cells(a,j,x,a.cell)
    V=bag[:,levels.get_indexer(h.block)]
    def rbs(c,dx):
        m=h[c].values
        return np.sqrt((V@(norm(m)**2)-2*np.sum((V@m)*dx,1))/np.maximum(V.sum(1),1)+np.sum(dx**2,axis=1))
    base=rbs(['jx','jy'],np.zeros_like(b))
    r0=rbs(['tx','ty'],np.zeros_like(b));r1=rbs(['tx','ty'],b)
    sg=1-r0/base
    sc=1-r1/base
    s=sky(h,z)
    pct=1-s['T']/s['J']
    # Pixel medians have a common offset within each realization.
    big=np.quantile(C-b,[.00625,.99375],axis=0)
    primary=np.quantile(C,[.00625,.99375],axis=0)
    db=norm(C)**2-norm(C-b)**2
    guard=ci(np.array(p1)/p-1);tg=ci(t1-t)
    w1=ci(p/pj-1);t0=ci(t-tj)
    bs=1/(n/n.sum()@(n/n.sum()))
    out=dict(n=len(a),blocks=(n>0).sum(),effective=bs,J=ci(J),T=ci(C),after=ci(C-b),simultaneous=primary,shifted=big,
        center_gain=ci(db),radius_change=guard,tail_change=tg,T_vs_J=w1,tail_vs_J=t0,
        shifted_vs_J=ci(np.asarray(p1)/pj-1),shifted_tail_vs_J=ci(t1-tj),spatial=s,spatial_gain=pct,
        spatial_ci=ci(sg),shifted_spatial_ci=ci(sc),T_p68=ci(p),J_p68=ci(pj),minus_p68=ci(p1),
        meet_T=bool(abs(primary).max()<=.30),meet_shift=bool(abs(big).max()<=.30),
        meet_spatial=bool(pct>=.1 and ci(sg)[0]>0),protected=bool(guard[1]<=.03 and tg[1]<=.002))
    # Linear slopes from sums of block normal equations. Bootstrap entire fields.
    ok=np.isfinite(a.obs_gi.to_numpy())
    X=np.column_stack([np.ones(len(a)),a.r.values-22,a.obs_gi.values-.7])[ok]
    if len(X)>50:
        z0=np.zeros((len(levels),3,5))
        np.add.at(z0,rows[ok],X[:,:,None]*np.c_[X,x[ok]][:,None,:])
        bs=np.einsum('ab,bij->aij',bag,z0)
        out['trends']=ci((np.linalg.pinv(bs[:,:,:3])@bs[:,:,3:])[:,1:])
        out['trends_n']=len(X)
    out['weighted']={}
    for k,w in [('ip',a.ip.values),('pixel',1/a.groupby('cell').physical_id.transform('size').values)]:
        out['weighted'][k]=dict(center=med(x,w),N=w.sum()**2/(w@w),p68=quant(norm(x),w,.68))
    out['blocks_used']=int(len(h))
    out['centred_J']=s['J']**2-norm(h[['jx','jy']].mean().values[None,:])[0]**2
    return out,db

def binmap(a,z):
    x=pm(a);j=jpm(a)
    k=cells(a,j,x,a.cell)
    h=hp.ang2pix(16,a.ra_deg,a.dec_deg,lonlat=True)
    other={'RING16':sky(cells(a,j,x,h),z),'origin':sky(cells(a,j,x,a.origin,5,False),z)}
    for w in (.21,.5,1.):
        dec=np.floor((a.dec_deg+90)/w)
        lab=dec*10000+np.floor(a.ra_deg*np.cos(np.deg2rad((dec+.5)*w-90))/w)
        other[str(w)]=sky(cells(a,j,x,lab,5,False),z)
    return dict(primary=sky(k,z),secondary=other,values=k.reset_index().values)
def monitor(a,s):
    # Exact deletion by group. Track removed in its entirety even if it contributed only once.
    idx=a.set_index('physical_id').index
    x=pm(a)
    out={}
    for tag,table in s.items():
        q=table[table.physical_id.isin(idx)]
        keep=idx.get_indexer(q.physical_id)
        counts=q.groupby('unit').size().values
        # Median ranks after removing sets; sparse deletions avoid rescanning whole vectors.
        ctr=centres(x)
        delta=[]
        order=x.argsort(axis=0)
        ranks=order.argsort(axis=0)
        for ix in q.groupby('unit').indices.values():
            cut=ranks[keep[ix]]
            if len(cut)>=len(x):continue
            ni=len(x)-len(cut)
            ranks2=np.array([[(ni-1)//2]*2,[ni//2]*2])
            for axis in (0,1):
                r=np.sort(cut[:,axis])-np.arange(len(cut))
                ranks2[:,axis]+=np.searchsorted(r,ranks2[:,axis],side='right')
            delta.append(x[order[ranks2,[0,1]],[0,1]].mean(0)-ctr)
        if delta:
            out[tag]=dict(groups=len(counts),neff=counts.sum()**2/(counts@counts),largest=counts.max()/len(a),
              minimum=np.min(delta,0),maximum=np.max(delta,0),sd=np.std(delta,0))
    return out

def units():
    q=[]
    for d in parts():
        a=pd.read_parquet(d/'visits.parquet',columns=['physical_id','night','exposure_id','survey'])
        q.append(a.drop_duplicates())
    tab=pd.concat(q,ignore_index=True)
    early=tab.survey.eq('SDSS')
    return {k:tab.loc[ok,['physical_id',c]].drop_duplicates().dropna().rename(columns={c:'unit'}) for k,ok,c in [
      ('run',early,'exposure_id'),('exposure',~early,'exposure_id'),('night',~early,'night')]}
def open_once():
    check()
    meta=read_summary(P/'zero.json')
    assert digest(P/'lock.json')==meta['input']
    freeze=D/'test_open.json'
    sign=dict(control=digest(P/'zero.json'),law=digest(P/'error.json'),position=digest(D/'T_positions.json'))
    if not freeze.exists():save_json(freeze,sign)
    assert sign==read_summary(freeze)
    f=locked()
    q=joinpm(f[f['sample'].isin(['control','test','galaxy'])])
    cal=np.load(verified(D/'cal.npz',meta['sealed']))
    z,b,shared=cal['z'],cal['draw'],cal['shared']
    cz=np.cov(b.T)
    levels,bag=spatial_blocks(f)
    summary={};geography={};intervals={};sensitivity={};power=[]
    clusters=units()
    assert q.physical_id.is_unique
    for tag,g in q.groupby('sample'):
        trace('scoring',tag,len(g))
        for mag,a in g.groupby('mag'):
            point=a if tag=='galaxy' else a[a.pointlike]
            vec=np.zeros(2) if tag=='galaxy' else z
            key=f'{tag}/{mag}'
            if not len(point):continue
            geography[key]=binmap(point,vec)
            if tag=='test':
                intervals[int(mag)],gains=interval(point,z,b,levels,bag)
                power.append(gains)
                sensitivity[key]=monitor(point,clusters)
            filters={'point':point,'all':a,'recommended':a[a.passes.eq(127)],'single':point[point.runs.eq(1)],'multi':point[point.runs>1],
                     'partial':point[(point.active_s<point.early)|(point.active_n<point.nfit-point.early)],
                     'dual':point[(point.active_s>0)&(point.active_n>0)],'weak_class':point[~point.star.ge(.8)],
                     'error_fail':point[(point.passes.astype(int)&64)==0]}
            filters.update({'sector'+str(k):v for k,v in point.groupby('fold')})
            filters['no_colour']=point[~np.isfinite(point.obs_gi)]
            for name,r in filters.items():
                summary[key+'/'+name]=score(r,z,cz,shared,tag!='galaxy')
            for name,r in [('point',point),('recommended',a[a.passes.eq(127)]),('all',a)]:
                for h,v in r.groupby('half'):
                    summary[f'{tag}/half{h}/{name}']=score(v,z,cz,shared,tag!='galaxy')
    trace('group sensitivity')
    wt=pd.read_parquet(D/'control_weights.parquet')
    control=q.merge(wt,on='physical_id')
    leakage={}
    test=q[q['sample'].eq('test')&q.pointlike]
    for kind,g in clusters.items():
        a=g[g.physical_id.isin(control.physical_id)]
        t=g[g.physical_id.isin(test.physical_id)]
        o=a[~a.unit.isin(t.unit)]
        s=control[~control.physical_id.isin(a[a.unit.isin(t.unit)].physical_id)]
        leakage[kind]=dict(train=a.unit.nunique(),test=t.unit.nunique(),unique=o.unit.nunique(),
            strict=len(s),strict_center=median_z(s) if s.mag.nunique()==2 else None)
    imp=ci(np.mean(power,axis=0))
    passes=bool(len(intervals)==2 and all(v['meet_shift'] and v['effective']>=5 and v['center_gain'][1]>=0 and
         v['protected'] and v['shifted_vs_J'][1]<=.03 and v['shifted_tail_vs_J'][1]<=.002 for v in intervals.values())
         and meta['max_change']<.3 and imp[0]>0 and not all(v['meet_T'] for v in intervals.values()))
    seal('test',dict(authorization=sign,n=len(q),summary=summary,interval=intervals,center_gain=imp,shift_pass=passes,strict=leakage))
    seal('spatial',dict(summary=geography,delete=sensitivity))
    trace('external QSO audit',imp,passes)
if __name__=='__main__':open_once()
