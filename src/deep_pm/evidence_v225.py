"""Ancillary contrasts on the predeclared populations only. No revised predictions."""
from .stellar_groups_v219 import _cluster_sample
from .supplement_v225 import *
from .catalogue_v223 import Catalogue
from .stellar_work_v220 import system
from .selection_v225 import parent,row
from . import cluster_v224 as ng
from .chromatic_visits_v29 import native as raw
def photpart(item):
    origin,q=item
    e=old.prod.REG[origin]
    ids=set(q.detection_id)
    path=Path(e['source'])
    if not (path/'detections.csv').exists():return None
    f=raw(path,e,ids,indexed=True)
    assert f.detection_id.is_unique
    return f[['detection_id','magnitude','magnitude_error','morphology']]
def phot(f,v,g):
    q=f[f.use.isin(['validate','development'])]
    h=v[v.sid.isin(q.sid)].merge(q[['sid','physical_id','origin','passes']],on='sid')
    with db224() as db:
        db.register('s',q[['physical_id']])
        frame=db.sql(f"""select physical_id,key_id,status,component,origin,r,pm_e,pm_n
            from read_parquet('{A}/private_index.parquet') semi join s using(physical_id)""").df()
    with Catalogue(B/'v2.23/release.json') as cat:
        src=cat.details(frame)
    d=src[['physical_id','fit_ids']].explode('fit_ids')
    assert not d.fit_ids.duplicated().any()
    match=h[['physical_id','detection_id']].merge(d,left_on=['physical_id','detection_id'],right_on=['physical_id','fit_ids'],how='outer',indicator=True)
    print('matched',match._merge.value_counts().to_dict(),flush=True)
    a=q.merge(src[['physical_id','magnitude_source','r','pm_e','pm_n']],on='physical_id',suffixes=['','_entry'])
    out={'membership':match._merge.value_counts().to_dict(),'max_r':abs(a.r-a.r_entry).max(),'max_pm':abs(pm(a,'A')-a[['pm_e','pm_n']].values).max(),
         'sources':{},'cross':{}}
    for key,x in a.groupby(['use','magnitude_source',(a.passes.astype(int)&64)>0,np.floor(a.r)]):
        if len(x)>=10:out['sources'][key]=row(x.assign(maximum_group_leverage=0,ve=x.Ave,vn=x.Avn))
    # Re-read only the signed r measurements for both directions of the noise control.
    r=h[h.kind.isin(['APO/r','DECam/r'])]
    with ProcessPoolExecutor(10,mp_context=get_context('fork')) as pool:
        samples=list(pool.map(photpart,list(r[['origin','detection_id']].groupby('origin'))))
    out['blocks']=[len(samples),sum(s is not None for s in samples)]
    if not out['blocks'][1]:return out
    p=r.merge(pd.concat(samples),on='detection_id',validate='1:1')
    p=p[p.magnitude.between(10,30)]
    for label,t in [('early',p[p.sd]),('late',p[~p.sd])]:
        t=t.copy()
        t['odd']=t.groupby('sid').night.rank(method='dense')%2
        for i in [0,1]:
            u=t[t.odd.eq(i)]
            x=t[t.odd.ne(i)]
            z=u.join(x.groupby('sid').magnitude.median().rename('other'),on='sid').dropna(subset=['other'])
            for lo in [21,22]:
                a=z[(z.r>=lo)&(z.r<lo+1)].copy()
                if len(a)<10:continue
                a[['pm_e','pm_n']]=a[['re','rn']]
                a['colorbin']=np.floor(a.obs_gi/.5)
                a['perm']=a.groupby(['group','colorbin'],dropna=False).other.transform(lambda v:np.roll(v,1))
                out['cross'][label,i,lo]=dict(n=a.sid.nunique(),visits=len(a),night=a.night.nunique(),p90=np.quantile(abs(a.magnitude-a.other),.9),
                    slopes=[slope(a,k,'group') for k in ['r','magnitude','other','perm']])
    return out
def physical(g,v,f):
    # Fixed local Schur sensitivity. Boundary groups held fixed, no production update.
    out=[]
    for (k,o),a in g[g.split.eq('dev')&g.role.eq('ref')].groupby(['component','origin']):
        if a.sid.nunique()<5:continue
        names=pd.Index(sorted(a.group.unique()))
        if not 4<=len(names)<=550:continue
        model=old.prod.CTX[2]
        G,rhs,w,E=system(a,names,'galaxy')
        p=native(a)
        X=design(a,model['terms'])
        coef=np.array(model['coefficient'])
        K=(p@X[:,:,12:])@coef[12:]
        M=(p@X[:,:,[2,3,6,7,10,11]])@coef[[2,3,6,7,10,11]]
        J=a[['jx','jy']].values
        movable=np.arange(1,len(names))
        inv=np.linalg.pinv(G[1:,1:],rcond=1.e-9,hermitian=True)
        def solve(y):
            return inv@rhs(y)[movable]
        j=solve(J)
        u=solve(J+K)-j
        z=solve(J+M)-j
        out.append([len(a),len(names),np.linalg.matrix_rank(inv),np.quantile(abs(u),.9,axis=0),
             np.quantile(abs(z),.9,axis=0),abs(solve(J+M+K)-j-u-z).max()])
    x=v[v.use.isin(['development','validate','gaia','ordinary','held'])].merge(
        g[['detection_id','ze','zn','sec_z','magnitude_error_median']],on='detection_id',validate='1:1')
    y={}
    for (role,band),a in x.groupby(['use','kind']):
        if band not in BANDS+['APO/r']:continue
        a=a.dropna(subset=['r','obs_gi','ze','zn','re','rn','fwhm','shape']).copy()
        if len(a)<20:continue
        # Within-source motion removed for ordinary stars by the signed J influence.
        if role=='ordinary':
            rates=a.sid.map(f.set_index('sid').AE)
            # Centre within each source before estimating residual patterns.
            motion=f.set_index('sid').loc[a.sid,['AE','AN']].values
            dt=a.time-a.groupby('sid').time.transform('mean')
            a[['re','rn']]-=motion*dt.values[:,None]
            a[['re','rn']]-=a.groupby('sid')[['re','rn']].transform('mean')
        rows={}
        for label,h in [('all',a),('east',a[a.ze>=0]),('west',a[a.ze<0])]:
            h=h.copy()
            if len(h)<20:continue
            h['shape']=h['shape'].eq('extended').astype(float)
            h['ce']=h.ze*(h.obs_gi-.7)
            h['cn']=h.zn*(h.obs_gi-.7)
            X=h[['r','obs_gi','ce','cn','shape','fwhm','re','rn']].to_numpy(dtype=float)
            X=subtract(X,h.group,1/h.groupby('sid').sid.transform('size').values)
            Y=X[:,6:];X=X[:,:6]
            def model(use):
                return np.linalg.lstsq(X[use],Y[use],rcond=1.e-8)[0]
            coef=model(np.ones(len(h),bool))
            night=pd.factorize(h.night)[0]%16
            part=[model(night!=i) for i in np.unique(night)]
            rows[label]=dict(n=h.sid.nunique(),visits=len(h),rank=np.linalg.matrix_rank(X),coef=coef,
                leave_night=np.std(part,0)*np.sqrt(len(part)-1),simple=np.linalg.lstsq(X[:,:2],Y,rcond=None)[0][0])
        y[role,band]=rows
    return dict(boundary=out,conditional=y)
def pairs(f,v,sync):
    out={}
    for tag,a in f.groupby('use'):
        if tag not in ['gaia','HLC','GPS1+','validate','cluster','held']:continue
        q=a.copy()
        if tag=='gaia':
            hist=pd.read_parquet(A/'private_gaia_predictions.parquet')
            sub=q[q.physical_id.isin(hist.physical_id[hist.local])]
            out['original745']=stat(sub)
        for k in FOUR:
            rr=[]
            for _,u in q.groupby('origin'):
                if len(u)<5:continue
                p=pm(u,k)
                s=sync[u.index,FOUR.index(k)]
                rr.append([len(u),*p.mean(0),*s.mean(0).std(0,ddof=1),*np.sqrt(np.sum(s.var(1,ddof=1),0))/len(u)])
            if rr:out[tag,k]=dict(fields=len(rr),rms=np.sqrt(np.mean(np.square(rr),0))[1:],med=med(np.array(rr)),rows=rr)
    # Covariance for signed contrasts, not quadrature across models.
    g=pd.read_parquet(B/'v2.23/private_cluster_check.parquet')
    cl=f[f.use.eq('cluster')].merge(g[['physical_id','on','faint','stratum']],on='physical_id')
    t,b,c=_cluster_sample(cl,'matched')
    i=f.set_index('sid').index.get_indexer(t.sid)
    w=np.array([b,c,c-b])
    z=np.einsum('an,nkdi->akdi',w,sync[i])
    out['change_common']=(z[:,3]-z[:,0]).std(1,ddof=1)
    out['change_bound']=z[:,3].std(1,ddof=1)+z[:,0].std(1,ddof=1)
    out['groups']=[]
    visits=v[v.sid.isin(t.sid)]
    for _,x in visits.groupby('group'):
        j=t.set_index('sid').index.get_indexer(x.sid)
        H=x[['hee','hen','hne','hnn']].values.reshape(-1,2,2)
        u=vec(H,-x[['me','mn']].values-x[['te','tn']].values*x.sd.to_numpy()[:,None])
        out['groups'].append([x.kind.iat[0],len(x),w[:,j]@u,np.quantile(np.linalg.norm(H,axis=(1,2)),.9)])
    return out
def main():
    global f,v,g
    f,v,sync=collect()
    g=data()
    if not (D/'public/groups.json').exists():save_json(D/'public/groups.json',clean(pairs(f,v,sync)))
    print('groups complete',flush=True)
    with ProcessPoolExecutor(1,mp_context=get_context('fork')) as pool:
        batch=pool.submit(independent)
        if not (D/'public/response.json').exists():save_json(D/'public/response.json',clean(physical(g,v,f)))
        batch.result()
    print('response complete',flush=True)
def independent():
    if not (D/'public/photometry.json').exists():save_json(D/'public/photometry.json',clean(phot(f,v,g)))
if __name__=='__main__':main()
