"""Only J: replay frozen physical groups, separate Gaia control and stellar target."""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from .io import digest,read_summary

RELEASE='83bcffaa47fc3a3d709cdef079d667d6f3b52e6932fe8413bec2f8b23810758b'


def xyz(ra,dec):
    a,d=np.deg2rad(ra),np.deg2rad(dec)
    return np.column_stack([np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)])


def write_private(f,p):
    assert len(f)>0
    if not p.exists():
        v=p.with_suffix('.writing')
        f.to_parquet(v,index=False,compression='zstd')
        assert not p.exists()
        v.replace(p)
    pd.testing.assert_frame_equal(f.reset_index(drop=True),pd.read_parquet(p),check_exact=True,check_dtype=False)


def panel(b,**kwargs):
    assert __debug__ and os.getenv('SLURM_JOB_ID') and digest(b/'v2.12/release.json')==RELEASE
    p=b/'v2.20/private_lock.parquet'
    assert digest(p)==read_summary(p.with_name('lock.json'))['source']
    t=pd.read_parquet(p,**kwargs)
    assert t.detection_id.is_unique and t.groupby('physical_id').role.nunique().max()==1
    return t


def metadata(b,d):
    """Freeze roles using only identities, observing features and astrometric locations."""
    fields='physical_id sid origin split role ra_deg dec_deg group night r obs_gi kind pointlike detection_id'.split()
    f=panel(b,columns=fields)
    u=f.drop_duplicates('physical_id').copy()
    u=u[['physical_id','sid','origin','split','role','ra_deg','dec_deg','r','obs_gi','pointlike']]
    sd=f.kind.eq('APO/r')
    ns=f.loc[~sd]
    u['cam']=u.sid.map(ns.kind.str.split('/').str[0].groupby(ns.sid).agg(lambda v:'|'.join(sorted(set(v.dropna())))))
    u['run']=u.sid.map(f.loc[sd].groupby('sid').group.first().str.rsplit(':',n=1).str[0])
    u['night']=u.sid.map(ns.groupby('sid').night.first())
    dist=2*np.sin(np.deg2rad(.5))
    u=u[np.linalg.norm(xyz(u.ra_deg,u.dec_deg)-xyz(211.3637,28.5344),axis=1)>2*np.sin(np.deg2rad(1.0))]
    t=u[u.split.eq('eval') & u.role.eq('test')]
    v=u[u.split.eq('dev')&~u.origin.isin(t.origin)].copy()
    v=v[cKDTree(xyz(t.ra_deg,t.dec_deg)).query(xyz(v.ra_deg,v.dec_deg))[0]>dist]
    assert len(t)>0 and not v.physical_id.isin(t.physical_id).any()
    for label,g in [('gaia',t),('dev',v)]:
        write_private(g,d/f'private_{label}.parquet')
        print('LOCKED',label,len(g),g.origin.nunique(),g.role.value_counts().to_dict(),flush=True)

AA=['hee','hen','hne','hnn']
PLANES=['ze','zn']
def angles(g,center,j):
    from .color_design_v26 import observing_geometry
    a=g.copy(deep=False)
    z=g.kind.str.partition('/')
    a['instrument']=z[0]
    a['band']=z[2]
    a['survey']=np.where(a.instrument.eq('APO'),'SDSS','NSC')
    a['exposure_id']=a.group
    _,tan,sec,_=observing_geometry(a,center)
    now=np.linalg.solve(j,tan[...,None])[...,0]
    return np.column_stack((now,sec))-g[['ze','zn','sec_z']].to_numpy()


def reference(b,k):
    from .continuous_reference import reference_frame
    p=b/'v2.12/production/reference'/f'component-{k:04d}'/'adopted.npz'
    r=read_summary(b/'v2.12/production/reference.json')
    assert digest(p)==r['components'][k]['sha']
    w=b/'v2.7/main-production/adopted_reference.json'
    assert digest(w)==r['parent']
    c=read_summary(w)['components'][k]
    q=b/c['folder']/'private_c0_unfiltered.npz'
    assert digest(q)==c['graph']
    with np.load(p,allow_pickle=False) as v:
        return reference_frame(q),v['names'],v['position'],v['draws']


def influence(A,delta):
    return np.einsum('pni,ni->p',A,delta)


def replay(z,base,g,m,model,external):
    """Replay cached J. Gaia propagation only enters residuals and uncertainty."""
    from .stellar_early_v216 import trial,setup_targets,icrs_motion,GP,solve_track
    from .unified_fit_v212 import apply
    from .astrometry import project
    g=g.sort_values(['sid','observation_time']).reset_index(drop=True)
    setup_targets(g)
    src=g.drop_duplicates('sid')
    limits=np.r_[src.index,len(g)]
    xy,t,c,j,draw,pht=apply(g,m,model)
    y=g[['jx','jy']].to_numpy()
    ix=g.gi0.to_numpy(int)
    assert (m[1][ix]==g.group.to_numpy()).all()
    if not external:
        err=angles(g,m[0],j)
        z['geometry'].append([len(g),int(np.isfinite(err).all(1).sum()),*np.nanmax(abs(err),axis=0)])
    check=project(g.ra_deg,g.dec_deg,m[0])-m[2][ix]+(xy-g[['cx','cy']].to_numpy())-y
    z['identity_max_mas'].append(abs(check).max())
    assert abs(check).max()<1e-4
    inv=np.linalg.inv(j)
    truth=g[['dxe','dxn']].to_numpy()
    gp=j@g[GP].to_numpy().reshape(-1,2,5)
    err=g[['mue','mun']].to_numpy()
    gt=g[['je','jn']].to_numpy()
    sd=g.kind.eq('APO/r').to_numpy()
    k90=g.kind.eq('90Prime/g').to_numpy()
    centers=xyz(src.ra_deg,src.dec_deg)
    # A smooth tangential field, gradient 1 mas/yr/deg around each original panel.
    ctr=pd.DataFrame(centers).groupby(src.origin.to_numpy()).transform('mean').to_numpy()
    dx=centers-ctr
    al=np.deg2rad(src.ra_deg.to_numpy())
    tangent=np.column_stack([-np.sin(al),np.cos(al),np.zeros(len(al))])
    injection=np.rad2deg(np.stack([(dx*tangent).sum(1),(dx*np.cross(centers,tangent)).sum(1)],axis=1))
    weight=np.zeros(len(g))
    hpm=np.zeros((len(g),4))
    differential=np.zeros_like(y)
    post=np.zeros_like(y)
    rows=[]
    syn=[]
    for i,(lo,hi,role) in enumerate(zip(limits,limits[1:],src.role)):
        s=slice(lo,hi)
        a=sd[s]
        assert a.any() and (~a).any()
        gaia=role=='test'
        fit,pm,H=trial(t[s],y[s],c[s],m[0],truth[s] if gaia else None)
        state=icrs_motion(*fit.coeff,m[0])
        raw=state['pm_icrs_masyr']
        if role=='QSO':z['pm_closure'].append(np.linalg.norm(raw-gt[lo])/max(1,np.linalg.norm(raw)))
        A=np.einsum('pni,nij->pnj',H,j[s])
        hpm[s]=A.transpose(1,0,2).reshape(-1,4)
        weight[s]=fit.weight
        # For stationary sources the nuisance centroid absorbs any common step.
        if gaia:
            residual=y[s]-truth[s]
        else:
            W=np.linalg.inv(c[s])*fit.weight[:,None,None]
            partial=y[s]-y[lo]
            residual=partial-np.linalg.solve(W.sum(0),influence(W.transpose(1,0,2),partial))
        diff=(inv[s]@residual[...,None])[...,0]
        differential[s]=diff
        post[s]=(inv[s]@fit.residual[...,None])[...,0]
        early=influence(A[:,a],diff[a])
        late=influence(A[:,~a],diff[~a])
        norm=np.linalg.norm(hpm[s],axis=1)
        total=norm.sum()
        if not external and k90[s].any() and z['n90']<128:
            z['n90']+=1
            delta=k90[s,None]*np.array([1.,0.])
            _,new,_=solve_track(t[s],y[s]+(j[s]@delta[...,None])[...,0],c[s],m[0])
            z['step90'].append(np.linalg.norm(new-raw-influence(A,delta)))
        if external:
            for field,delta in zip(['constant','gradient'],[np.array([5.,-5.]),injection[i]]):
                mod=motion_offset(t[s],j[s],delta)
                upd,response,_=trial(t[s],y[s]+mod,c[s],m[0],truth[s])
                shifted=icrs_motion(*upd.coeff,m[0])['pm_icrs_masyr']
                z[field].append([*delta,*(shifted-raw-delta),*(response-pm-delta),
                                 abs(upd.weight-fit.weight).max()])
        noise=m[3][ix[s]]+draw[s]
        d=-np.einsum('pni,ndi->dp',H,noise)
        P=np.einsum('pni,nij->pj',H,pht[s])
        V=np.einsum('pni,nij,qnj->pq',H,c[s]/fit.weight[:,None,None],H)+np.cov(d.T)+P@P.T
        G=np.einsum('pni,nij->pj',H,gp[s]) if gaia else np.zeros((2,5))
        G=G@G.T
        V+=G
        syn.append(d.ravel())
        gauge=A.sum(1)
        rows.append((*pm,*raw,*state['position_deg'],*err[lo],V[0,0],V[1,1],V[0,1],G[0,0],G[1,1],G[0,1],
                     *early,*late,*np.mean(diff[a],axis=0),*np.mean(diff[~a],axis=0),
                     norm.max()/total,norm[k90[s]].sum()/total,np.ptp(t[s]),np.linalg.norm(early+late-pm),
                     np.linalg.norm(gauge),hi-lo))
    cols='e n pm_e pm_n ra0 dec0 gaia_e gaia_n ve vn cen ge gn gen se sn le ln me mn ne nn leverage g90 years closure gauge visits'.split()
    q=src['physical_id role sid origin pointlike r obs_gi refmag'.split()].reset_index(drop=True)
    targets=pd.concat([q,pd.DataFrame(rows,columns=cols)],axis=1)
    if external:
        return targets,pd.DataFrame(syn,columns=[f'd{i}' for i in range(96)])
    keep='physical_id sid origin role group kind night observation_time geom r dc chrom magok p22 fwhm shape pointlike magnitude_error_median ze zn sec_z'.split()
    v=g[keep].copy()
    v[AA]=hpm
    v[['e','n']]=differential
    v[['post_e','post_n']]=post
    v['w']=weight/(2500+np.mean(g[['sigma_east_mas','sigma_north_mas']].to_numpy()**2,axis=1))
    v['lev']=np.linalg.norm(hpm,axis=1)
    v.lev/=v.groupby('sid').lev.transform('sum')
    v['k']=v.geom&v.chrom&v.kind.isin(['DECam/g','DECam/r','DECam/z'])
    v['l']=v.chrom&v.pointlike&v.kind.isin(['DECam/g','DECam/r','DECam/z'])
    v['m']=v.magok&v.pointlike&v.kind.isin(['DECam/g','DECam/r','DECam/z'])
    return targets,v


def motion_offset(t,j,delta):
    return (j@delta)*(np.asarray(t)[:,None]-2015.5)

def bands(v):
    """Exposure-fixed signed DCR, repeated with the stated placebos."""
    def n0(g):return [len(g),g.sid.nunique(),g.group.nunique(),g.night.nunique()]
    main=v[v.chrom&v.magok&v.geom&v.kind.notna()].copy()
    g=main.groupby('group',sort=False)
    main['shuffle']=g.dc.transform(lambda a:np.random.default_rng(224+int(a.index[0])).permutation(a.to_numpy()))
    main['host']=main['shape'].eq('extended').astype(float)
    main['dF']=main.fwhm.fillna(0)*main.host
    main['dm']=main.r-21
    main['err']=main.magnitude_error_median
    shared=(main.groupby(['kind','group']).role.nunique()==3)
    same=set(shared[shared].index.get_level_values('group'))
    stats={}
    for (kind,role),u in main.groupby(['kind','role']):
        def report(t):
            if len(t)<30:return {'n':n0(t)}
            return {'n':n0(t),**regression(t)}
        tag=str(kind)+' '+role
        stats[tag]=report(u)
        if 'coefficient' not in stats[tag]:continue
        r=stats[tag]
        for key,subs in [('matched',u[u.group.isin(same)]),('fullPM20',u[u.clipped]),
                         ('east',u[u.ze>0]),('west',u[u.ze<0])]:
            test=report(subs)
            r[key]={k:test[k] for k in ['n','coefficient','lo','hi','rank','condition'] if k in test}
        r['shuffle']=regression(u,placebo=True).get('coefficient')
        r['postfit']=regression(u,post=True).get('coefficient')
        r['airmass']=[profile(q) for _,q in u.groupby(pd.cut(u.sec_z,[.999,1.15,1.4,5]),observed=False)]
    return stats


def profile(u):
    z=u[PLANES].to_numpy()
    f=np.linalg.norm(z,axis=1)
    g=f>1e-6
    if g.sum()<10:return {'n':len(u)}
    unit=z[g]/f[g,None]
    y=u[['e','n']].to_numpy()[g]
    return {'n':len(u),'zenith':np.median(np.sum(unit*y,axis=1)),
            'perpendicular':np.median(np.sum(unit[:,::-1]*[-1,1]*y,axis=1))}


def subtract_group(x,w,group):
    y=x.reshape(len(w),-1)
    den=np.bincount(group,weights=w)
    mean=np.zeros((len(den),y.shape[1]))
    np.add.at(mean,group,w[:,None]*y)
    return (y-mean[group]/den[group,None]).reshape(x.shape)


def solve(gram):
    scale=np.sqrt(np.maximum(np.diagonal(gram)[:-1],0))
    keep=scale>1.e-8*max(1e-12,scale.max())
    d=np.where(keep,scale,1.)
    u=gram[:-1,:-1]/d[:,None]/d[None,:]
    u*=np.outer(keep,keep)
    values=np.linalg.eigvalsh(u)
    rank=int(np.sum(values>values[-1]*1e-9))
    cond=np.sqrt(values[-1]/values[-rank]) if rank else np.nan
    c=np.linalg.pinv(u,rcond=1e-9,hermitian=True)@(gram[:-1,-1]/d)/d
    return np.r_[c,-1.],rank,int(keep.sum()),cond


def jack_stats(samples,beta):
    if len(samples)<5:return None,None
    from scipy.special import stdtrit
    scale=np.std(samples,axis=0)*np.sqrt(len(samples)-1)*stdtrit(len(samples)-1,.975)
    return beta-scale,beta+scale


def regression(f,placebo=False,post=False):
    columns=['dc','dm','host','dF','err']
    n=2*len(columns)
    X=np.zeros((len(f),2,n+3))
    X[:,0,0:n:2]=X[:,1,1:n:2]=f[columns].to_numpy(float)
    X[:,:,-3]=f[['ze','zn']].to_numpy()*f['shuffle' if placebo else 'dc'].to_numpy()[:,None]
    X[:,:,-2]=X[:,::-1,-3]*[-1,1]
    X[:,:,-1]=f[['post_e','post_n'] if post else ['e','n']].to_numpy()
    w=f.w.to_numpy()
    w=w/np.median(w)
    grp=pd.factorize(f.group)[0]
    z=subtract_group(X,w,grp)*np.sqrt(w[:,None,None])
    G=z.reshape(-1,z.shape[-1])
    gram=G.T@G
    a,rank,active,condition=solve(gram)
    out=dict(rank=rank,active=active,condition=condition)
    if rank!=active or np.min(np.diag(gram)[[0,1,2,3,-3,-2]])<1.e-8:
        return out
    out['coefficient']=a[:-1]
    if placebo or post:return out
    # Leave whole physical nights out. APO run used as a larger block when available.
    keys=f.night if f.kind.iloc[0]!='APO/r' else f.group.str.rsplit(':',n=1).str[0]
    samples=[]
    alt=[]
    rmse=[]
    T=[]
    for ids in keys.groupby(keys).indices.values():
        g=G[(2*np.asarray(ids)[:,None]+np.arange(2)).ravel()]
        h=g.T@g
        W=gram-h
        b,r,ac,_=solve(W)
        # omit just the colour-times-zenith column
        pick=np.arange(len(a))!=len(a)-3
        c,_,_,_=solve(W[pick][:,pick])
        if r<active or ac<active:continue
        samples.append(b[:-1])
        alt.append(float(b@h@b))
        rmse.append(float(c@h[pick][:,pick]@c))
        T.append(w[ids].sum()*2)
    out['lo'],out['hi']=jack_stats(samples,a[:-1])
    out['loo']=[len(samples),keys.nunique(),*(np.sqrt(np.maximum([sum(rmse),sum(alt)],0)/sum(T)) if T else [None,None])]
    # Keep the differential operator at the original weights. Uncentered fitted
    # response excludes the unknown common intercept, never a new calibration.
    h=f[AA].to_numpy().reshape(-1,2,2)
    effects=[]
    for cols in [[-3],[0,1],[2,3]]:
        delta=X[:,:,cols]@a[cols]
        v=(h@delta[...,None])[...,0]
        V=pd.DataFrame(v).groupby(f.sid.to_numpy()).sum().to_numpy()
        effects.append([*np.median(V,axis=0),*np.percentile(abs(V),90,axis=0)])
    out['projected_masyr']=effects
    out['zenith_masyr_mag']=np.median(pd.DataFrame(a[-3]*(h@f[['ze','zn']].to_numpy()[...,None])[...,0]).groupby(f.sid.to_numpy()).sum().to_numpy(),0)
    w0=w/w.sum()
    corr=(X@a)*-1
    out['before_differential_intercept_mas']=np.sum(corr*w0[:,None],axis=0)
    out['median_mas']=np.median(X[:,:,-1],axis=0)
    # Data for conditional trends: group intercept removed, other columns partialled.
    y=-(z@a)/np.sqrt(w[:,None])
    bins=[]
    for column,axis in [(-3,0),(-2,0),(2,0),(3,1)]:
        d=z[:,:,column]/np.sqrt(w[:,None])
        if column>=0:d[:,1-axis]=0.
        x=np.linalg.norm(d,axis=1)*np.where(d[np.arange(len(d)),np.argmax(abs(d),axis=1)]>=0,1.,-1.)
        yn=np.sum(y*d,axis=1)/np.where(x!=0,x,1.)+x*a[column]
        valid=x!=0
        rows=[]
        for ids in np.array_split(np.flatnonzero(valid)[np.argsort(x[valid])],min(8,max(1,int(valid.sum()//50)))):
            if len(ids)<30:continue
            q=yn[ids]
            rows.append([len(q),np.median(x[ids]),np.median(q),np.mean(q),
                         np.mean(q*w[ids])/w[ids].mean(),1.4826*np.median(abs(q-np.median(q)))])
        bins.append(rows)
    out['trends']=bins
    return out


def relative(v):
    """Direct paired NSC minus APO using the same objects, no common-frame claim."""
    out={}
    u=v[v.chrom&v.magok&v.geom].copy()
    u['dm']=u.r-21
    u['ze_dc']=u.ze*u.dc
    u['zn_dc']=u.zn*u.dc
    cols=['e','n','ze_dc','zn_dc']
    for role,f in u.groupby('role'):
        early=f[f.kind.eq('APO/r')].groupby('sid')[cols].mean()
        for kind,x in f[~f.kind.eq('APO/r')].groupby('kind'):
            late=x.groupby('sid')[cols].mean()
            ids=early.index.intersection(late.index)
            if len(ids)<25:continue
            y=late.loc[ids].to_numpy()[:,:2]-early.loc[ids].to_numpy()[:,:2]
            src=x.drop_duplicates('sid').set_index('sid').loc[ids]
            D=np.column_stack([np.ones(len(ids)),src.dc,src.dm,late.loc[ids].to_numpy()[:,2:],early.loc[ids].to_numpy()[:,2:]])
            coef,_,rank,s=np.linalg.lstsq(D,y,rcond=1.e-9)
            jack=[]
            for origin in src.origin.unique():
                k=(src.origin!=origin).to_numpy()
                alt,_,r,_=np.linalg.lstsq(D[k],y[k],rcond=1.e-9)
                if r==rank:jack.append(alt)
            lo,hi=jack_stats(jack,coef)
            out[str(kind)+' '+role]=dict(n=len(ids),groups=len(jack),rank=rank,condition=s[0]/max(1.e-15,s[-1]),median=np.median(y,0),
                                          coefficient=coef,lo=lo,hi=hi)
    return out

def counterfactual(data,q,v,centers,results):
    """Remove estimated 90Prime g zenith response; compare linear and IRLS locally."""
    from .astrometry import years
    from .coordinate_metric import native_covariance,forward_jacobian
    from .stellar_early_v216 import trial
    out={}
    for role in q.role.unique():
        r=results.get('90Prime/g '+role,{})
        if 'coefficient' not in r:continue
        slope=r['coefficient'][-2]
        z=v[v.kind.eq('90Prime/g')&v.chrom&v.geom&v.magok&v.role.eq(role)]
        if z.empty:continue
        x=-slope*z.dc.to_numpy()[:,None]*z[PLANES].to_numpy()
        A=z[AA].to_numpy().reshape(-1,2,2)
        delta=pd.DataFrame((A@x[...,None])[...,0]).groupby(z.sid.to_numpy()).sum()
        ref=q.set_index('sid').loc[delta.index]
        subst=ref[['e','n']].to_numpy()+delta.to_numpy()
        take=set(ref.sort_values('g90',ascending=False).head(64).index)
        err=[]
        for sid,g in data[data.sid.isin(take)].groupby('sid'):
            center=centers[g.component.iat[0]]
            j=forward_jacobian(g.ra_deg,g.dec_deg,center)
            c=j@native_covariance(g[['sigma_east_mas','sigma_north_mas']],50.)@j.transpose(0,2,1)
            dxy=np.zeros((len(g),2))
            mask=g.kind.eq('90Prime/g')&g.chrom&g.magok&g.sec_z.between(1.,5.)&g[PLANES].notna().all(1)
            dxy[mask]=-slope*(g.loc[mask,'obs_gi'].to_numpy()[:,None]-.7)*g.loc[mask,PLANES].to_numpy()
            y=g[['jx','jy']].to_numpy()+(j@dxy[...,None])[...,0]
            truth=g[['dxe','dxn']].to_numpy() if role=='test' else None
            _,pm,_=trial(years(g.observation_time),y,c,center,truth)
            err.append(np.linalg.norm(pm-ref.loc[sid,['e','n']].to_numpy(float)-delta.loc[sid].to_numpy()))
        out[role]=dict(n=len(ref),slope=slope,n_replayed=len(err),
            replay_error=np.percentile(err,[50,90,100]),before=ref[['e','n']].median().to_numpy(),after=np.median(subst,0),
            absolute90=np.percentile(abs(delta.to_numpy()),90,axis=0))
    return out


def end_summary(q,v):
    out={}
    for label,s in q.groupby('role'):
        for a,b in [(0,21),(21,22),(22,23),(23,23.5)]:
            g=s[s.r.ge(a)&s.r.lt(b)]
            if len(g)<5:continue
            fb=v[v.sid.isin(g.sid)]
            bins={}
            for kind,m in fb.groupby('kind'):
                mask=m[['k','l','m']].to_numpy()
                lev=m.lev.to_numpy()
                bins[str(kind)]=[m.sid.nunique(),len(m),m.night.nunique(),m.group.nunique(),
                                 *mask.sum(0),*(lev@mask/len(g)),sum(lev)/len(g)]
            out[label+str(a)]=dict(n=len(g),point=int(g.pointlike.sum()),bands=bins,
                  median=g[['e','n','se','sn','le','ln','me','mn','ne','nn']].median().to_numpy(),
                  g90_area=[int((g.g90>c).sum()) for c in (0,.05,.10,.25)],
                  closure90=[np.percentile(g.closure,90),g.closure.max()],gauge_p90=np.percentile(g.gauge,90))
    return out


def leakage(d,s,external):
    import pyarrow.parquet as pq
    if external:
        pred=pd.read_parquet(d/'private_gaia_predictions.parquet')
        assert pred.physical_id.is_unique and set(s.physical_id)==set(pred.physical_id)
    tree=cKDTree(xyz(s.ra_deg,s.dec_deg))
    radius=2*np.sin(np.deg2rad(1./3600))
    keep=np.ones(len(s),bool)
    seen=0
    # Held-out galaxy reference labels can differ from the master key.
    cols=['physical_id','role','reserve','ra_deg','dec_deg']
    for t in pq.ParquetFile(d/'private_roles.parquet').iter_batches(batch_size=262144,columns=cols):
        f=t.to_pandas()
        q=f[f.role.isin(['dev','control']) if external else f.reserve|f.role.ne('dev')]
        keep &= ~s.physical_id.isin(q.physical_id).to_numpy()
        if len(q):
            ids=tree.query_ball_point(xyz(q.ra_deg,q.dec_deg),radius)
            found=[i for row in ids for i in row]
            keep[found]=False
            seen+=len(found)
    print('role veto incl. angular',len(s),seen,int(keep.sum()),flush=True)
    if external:assert keep.all(), 'stellar evaluation overlaps unreserved dev/control'
    else:
        s=s[keep]
        t=pd.read_parquet(d/'private_gaia.parquet')
        assert not set(t.physical_id).intersection(s.physical_id)
    return s




def budget_density(q):
    out=[]
    for (role,branch),g in q.groupby(['role','pointlike']):
        if len(g)<30:continue
        for key in ('e','n','se','sn','le','ln'):
            x,y=g.r.to_numpy(),g[key].to_numpy()
            h,xe,ye=np.histogram2d(x,y,bins=(56,64),range=((16.5,23.5),(-16,16)))
            bins=[]
            for l in np.arange(16.5,23.5,.5):
                ok=np.isfinite(y)&(x>=l)&(x<l+.5)
                if ok.sum()<20:continue
                z=y[ok]
                groups=g.origin.to_numpy()[ok]
                med=np.median(z)
                loo=[np.median(z[groups!=gid]) for gid in np.unique(groups)] if len(np.unique(groups))>=5 else []
                low,high=jack_stats(loo,med)
                bins.append([np.median(x[ok]),med,int(len(z)),1.4826*np.median(abs(z-med)),low,high])
            out.append(dict(role=role,point=branch,field=key,n=len(x),hist=h.astype(int),x=xe,y=ye,medians=bins))
    return out


def support(q,v):
    """Distinct source denominators for branch, band, cadence, and PM leverage."""
    v=v.copy()
    s=q.set_index('sid').copy()
    se=v.kind.eq('APO/r')
    g=v[~se]
    s['camera']=g.kind.str.split('/').str[0].groupby(g.sid).agg(lambda x:'+'.join(sorted(set(x.dropna()))))
    s['multi']=v.loc[se].group.str.rsplit(':',n=1).str[0].groupby(v.sid[se]).nunique().gt(1)
    s['simult']=g.groupby(['sid','night']).kind.nunique().groupby(level=0).max().gt(1)
    s['with_k']=v.groupby('sid').k.any()
    s['err']=v.groupby('sid').magnitude_error_median.first().gt(.1)
    s['rbin']=pd.cut(s.r,[0,21,22,23,23.5],right=False,labels=['bright','21','22','23'])
    totals=[]
    for field in ['pointlike','with_k','multi','camera','simult','err']:
        for (label,b,flag),w in s.groupby(['role','rbin',field],observed=True):
            if len(w)<10:continue
            estimates=w[['e','n','se','sn','le','ln']].to_numpy()
            b0=np.median(estimates,0)
            deleted=[np.median(estimates[w.origin.to_numpy()!=i],0) for i in w.origin.unique()] if w.origin.nunique()>=5 else []
            lo,hi=jack_stats(deleted,b0)
            totals.append(dict(role=label,rbin=str(b),field=field,flag=flag,n=len(w),origins=w.origin.nunique(),median=b0,
                lo=lo,hi=hi,mean=estimates.mean(0),lev=np.median(w.leverage)))
    # Exact rank of the early/late step after removing the unknown stellar
    # position and a free proper motion in one local angular coordinate.
    ut=(v.observation_time-v.groupby('sid').observation_time.transform('mean'))/365.25
    tx=ut/v.groupby('sid').observation_time.transform('std').replace(0,np.nan)*365.25
    u=np.stack([np.ones(len(v)),se.astype(float),(~se).astype(float),tx],axis=1)
    ranks={}
    for label,f in v.groupby('role'):
        S=[]
        for ids in f.groupby('sid').indices.values():
            x=u[f.index.to_numpy()[ids]]
            S.append(np.linalg.svd(x,compute_uv=False))
        a=np.array([np.pad(i,(0,4-len(i))) for i in S])
        rank=(a>1.e-8*a[:,0,None]).sum(1)
        good=rank==3
        ranks[label]=dict(n=len(S),counts=np.bincount(rank,minlength=5),condition=np.percentile(a[good,0]/a[good,2],[50,90,99]) if good.any() else None,
                           worst_null=np.max(a[:,3]/a[:,0]))
    # Raw residual distributions ≠ conditional slopes. Use consistent bin edges.
    dist=[]
    v=v[v.chrom&v.geom&v.magok]
    for (kind,role,point),w in v.groupby(['kind','role','pointlike']):
        if w.sid.nunique()<15:continue
        z=w[PLANES].to_numpy()
        amp=np.maximum(np.linalg.norm(z,axis=1),1.e-12)
        u=z/amp[:,None]
        y=w[['e','n']].to_numpy()
        x=amp*w.dc.to_numpy()
        for tag,value in [('parallel',(y*u).sum(1)),('cross',(y*u[:,::-1]*[-1,1]).sum(1))]:
            h,xe,ye=np.histogram2d(x,value,bins=(48,72),range=((-1.5,1.5),(-180,180)))
            med=[]
            for a,b in zip(np.arange(-1.5,1.49,.3),np.arange(-1.2,1.51,.3)):
                inside=(x>=a)&(x<b)
                if inside.sum()>=30:
                    m=np.median(value[inside])
                    med.append([np.median(x[inside]),m,int(inside.sum()),1.4826*np.median(abs(value[inside]-m))])
            dist.append(dict(kind=str(kind),role=role,point=point,coordinate=tag,objects=w.sid.nunique(),n=len(w),hist=h.astype(int),
                             x=xe,y=ye,medians=med))
    return dict(strata=totals,rank=ranks,histograms=dist,density=budget_density(q))


def run(b,d,action):
    from .io import save_json
    from .unified_model_v212 import clean
    from time import monotonic
    import resource
    started=monotonic()
    external=action=='external'
    assert action in ('development','external')
    root=b/'v2.12'
    lock=read_summary(root/'lock.json')
    assert read_summary(root/'adoption.json')['lock']==digest(root/'lock.json')
    z=dict(geometry=[],identity_max_mas=[],step90=[],n90=0,pm_closure=[],constant=[],gradient=[])
    p=d/('private_gaia.parquet' if external else 'private_dev.parquet')
    roi=pd.read_parquet(p)
    roi=roi[roi.role.isin(['test'] if external else ['QSO','held','test'])]
    z['before']=roi.role.value_counts().to_dict()
    roi=leakage(d,roi,external)
    z['after']=roi.role.value_counts().to_dict()
    z['source']={str(path.name):digest(path) for path in [p,b/'v2.20/lock.json',root/'lock.json',root/'production/reference.json',
                   d/'private_roles.parquet',Path(__file__)]+([d/'private_gaia_predictions.parquet'] if external else [])}
    print('replay',action,z['before'],z['after'],flush=True)
    data=panel(b,filters=[('split','=','eval' if external else 'dev'),('role','in',list(z['after']))],use_threads=False)
    data=data[data.physical_id.isin(roi.physical_id)]
    assert len(roi)==data.physical_id.nunique()
    out=[]
    centers={}
    for k,t in data.groupby('component'):
        m=reference(b,k)
        centers[k]=m[0]
        print('component',k,len(t),flush=True)
        out.append(replay(z,b,t,m,lock['model'],external))
        del m
    q=pd.concat([x[0] for x in out],ignore_index=True)
    v=pd.concat([x[1] for x in out],ignore_index=True)
    assert q.physical_id.is_unique and set(q.physical_id)==set(roi.physical_id)
    assert np.isfinite(q[['ve','vn','cen','e','n']]).all().all() and (q.ve*q.vn>q.cen**2).all()
    z['n_visits']=len(data)
    z['closure_max']=q.closure.max()
    z['J_pm_max_relative']=max(z.pop('pm_closure'),default=None)
    z['step90_norm_difference']=np.percentile(z['step90'],[50,90,100]) if len(z['step90']) else None
    z.pop('step90')
    if external:
        write_private(q,d/'private_truth.parquet')
        write_private(pd.concat([q[['physical_id']],v],axis=1),d/'private_gaia_sync.parquet')
        for label in ['constant','gradient']:
            test=np.array(z[label])
            z[label]=dict(n=len(test),applied_rms=np.mean(test[:,:2]**2,axis=0)**.5,
                          maximum=np.max(abs(test[:,2:]),axis=0),p90=np.percentile(abs(test[:,2:]),90,axis=0))
        z['external']={'origins':q.origin.nunique(),'median':q[['e','n']].median().to_numpy(),
                       'direct':np.median(q[['pm_e','pm_n']].to_numpy()-q[['gaia_e','gaia_n']].to_numpy(),0),
                       'median_sigma':np.sqrt(q[['ve','vn','ge','gn']].median().to_numpy())}
    else:
        v['clipped']=v.sid.isin(q[q.e.abs().le(20)&q.n.abs().le(20)].sid)
        write_private(q,d/'private_physical_sources.parquet')
        write_private(v,d/'private_physical_visits.parquet')
        z['summary']=end_summary(q,v)
        z['relative']=relative(v)
        z['residuals']=bands(v)
        z['counterfactual']=counterfactual(data,q,v,centers,z['residuals'])
    z['wall_s']=monotonic()-started
    z['peak_KiB']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    dest=d/'public'/('physics_'+action+'.json')
    save_json(dest,clean(z))
    if not external:
        source={key:digest(d/f'private_physical_{key}.parquet') for key in ['sources','visits']}
        save_json(d/'public/physics_support.json',clean(dict(source=source,**support(q,v))))
    print('completed physics',action,len(q),z['wall_s'],flush=True)


if __name__=='__main__':
    b=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    run(b,b/'v2.24',sys.argv[1])
