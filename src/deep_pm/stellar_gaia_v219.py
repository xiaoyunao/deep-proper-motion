"""P2c. Frozen bright Gaia control only. No writes, no use of P3 stars.
Conditional covariance is propagated through the actual sparse prediction map,
including cross-star terms from repeated anchors and the synchronous T field.
"""
from pathlib import Path
import os
import hashlib

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree

from . import stellar_pairs_v218 as pairs, stellar_fit_v218 as replay
from .coordinate_metric import sky_basis
from .io import read_summary, digest
from .unified_model_v212 import clean

old = replay.old
D = replay.D
SEED = 21903
RADIUS = .30
MINIMUM = 4
BLOCKS = 480
LIMIT = 384


def split(f, dev_groups, dev_nights):
    """Whole sky tiles, including any crossing by the same star at another visit."""
    tile = (np.floor(f.ra_deg.to_numpy()*20).astype(int)%7200)*3601 + (
        np.floor((f.dec_deg.to_numpy()+90)*20).astype(int))
    check = ((tile*1217 + tile//7 + 29) % 3) == 0
    held = f.sid.isin(f.sid[check]).to_numpy()
    # A star touching any reserved sky cell is never an anchor, even outside it.
    eligible = (f.kind.str.startswith('DECam/') & ~f.group.isin(dev_groups)
                & ~f.night.isin(dev_nights)).to_numpy(dtype=bool,na_value=False)
    return eligible & check, eligible & ~held


def _spatial(centers, anchors, precision):
    hit = cKDTree(centers[:,0]).sparse_distance_matrix(
        cKDTree(anchors[:,0]), 2*np.sin(np.deg2rad(RADIUS)/2),output_type='coo_matrix')
    d = 2*np.rad2deg(np.arcsin(.5*hit.data))
    w = precision[hit.col]*np.maximum(1.-(d/RADIUS)**2,0.)**2
    c,s = replay.grid.rotation(anchors[hit.col],centers[hit.row])
    total = np.bincount(hit.row,weights=w,minlength=len(centers))
    valid = (np.bincount(hit.row,weights=(w>0),minlength=len(centers))>=MINIMUM) & (total>0)
    z = w*(c+1j*s)/np.where(valid,total,1.)[hit.row]*valid[hit.row]
    return sparse.csr_matrix((z,(hit.row,hit.col)),shape=hit.shape),valid


def kernel(ref,q,anchors,precision,target):
    """Remove constant and spatial linear modes on actual supported q-weighted galaxies.

    Each row maps anchor E+iN into target E+iN. The unsupported rows of *both*
    the raw predictor and its projection are zero. Never manufacture anchor data.
    """
    R,use = _spatial(ref,anchors,precision)
    K,valid = _spatial(target,anchors,precision)
    if use.sum()<6 or not valid.any():
        return None
    v = q*use
    center = v@ref[:,0]
    a,b,c = center
    basis = sky_basis(np.rad2deg(np.arctan2(b,a)),np.rad2deg(np.arctan2(c,np.hypot(a,b))))
    def design(x):
        return np.column_stack([np.ones(len(x)),x[:,0]@basis[1:].T/np.deg2rad(RADIUS)])
    X = design(ref)
    P = X.T*v
    normal = P@X
    if np.linalg.cond(normal)>1.e7:
        return None
    L = P@R
    beta = np.linalg.solve(normal,L)
    # Operator bound for the change to the weighted monopole per unit signal.
    null = np.max(np.abs(L-normal@beta),axis=0).sum()/v.sum()
    net = K.toarray()-valid[:,None]*(design(target)@beta)
    return net,int(use.sum()),null,beta[0]


def _basis(df):
    return sky_basis(df.ra_deg.to_numpy(float),df.dec_deg.to_numpy(float))


def _real_mat(op):
    """Interleave E,N rows and columns of a complex-linear sparse operator."""
    m = op.tocoo()
    i,j,z=m.row,m.col,m.data
    mat=sparse.csr_matrix((np.r_[z.real,-z.imag,z.imag,z.real],
         (np.r_[2*i,2*i,2*i+1,2*i+1],np.r_[2*j,2*j+1,2*j,2*j+1])),
         shape=tuple(2*n for n in m.shape))
    mat.eliminate_zeros()
    return mat


def predict(f,refs,targets,anchors,inv):
    by = f[targets].groupby('group',observed=True).groups
    a = f[anchors].assign(precision=inv[anchors]).sort_values('precision',ascending=False)
    ix = a.drop_duplicates(['group','sid']).groupby('group',observed=True).groups
    rid = refs.groupby('group',observed=True).indices
    ids = sorted((k for k in by if k in ix and len(ix[k])>=MINIMUM),
                 key=lambda k:hashlib.sha256(str(k).encode()).digest())
    rng=np.random.default_rng(SEED)
    perm=np.arange(len(f))
    y=f[['x','y']].to_numpy(float)
    u,v,w,stats=[],[],[],[]
    for k in ids[:LIMIT]:
        if k not in rid:
            continue
        i,j=by[k].to_numpy(),ix[k].to_numpy()
        sub=refs.iloc[rid[k]]
        res=kernel(_basis(sub),sub.q.to_numpy(float),_basis(f.iloc[j]),inv[j],_basis(f.iloc[i]))
        if res is None:
            continue
        mat,nref,bound,shift=res
        ii,jj=np.nonzero(mat)
        u.append(i[ii])
        v.append(j[jj])
        w.append(mat[ii,jj])
        perm[j]=rng.permutation(j)
        z=y[j,0]+1j*y[j,1]
        stats.append([len(j),nref,bound*np.max(np.abs(z)),abs(shift@z)])
    op=_real_mat(sparse.csr_matrix((np.concatenate(w),(np.concatenate(u),np.concatenate(v))),
        shape=(len(f),len(f))) if w else sparse.csr_matrix((len(f),len(f)),dtype=complex))
    info=dict(eligible_groups=len(by),anchor_groups=len(ids),attempted=min(len(ids),LIMIT),
              accepted=len(stats),visits=int(targets.sum()),possible_anchors=int(anchors.sum()))
    if stats:
        info.update(median_anchors=np.median(stats,axis=0)[0],reference_visits=np.sum(stats,axis=0)[1],
                    max_drift_mas=np.max(stats,axis=0)[2],median_projected_constant=np.median(stats,axis=0)[3])
    return op,perm,info


def _source_gradient(g,sid):
    """Same Gaia 5D and colour/magnitude draws at every visit of an identity."""
    n,d,k=g.shape
    ids=pd.factorize(sid)[0]
    row=np.arange(n*d)
    return sparse.csr_matrix((g.ravel(),(np.repeat(row,k),
        (np.repeat(ids,d)[:,None]*k+np.arange(k)).ravel())),shape=(n*d,k*(ids.max()+1)))


def variance(H,B,sigma,grad,common,w):
    """Target influence H, positive predicted-anchor influence B in common visit order.

    Target and anchor identities are mutually exclusive. Source-local gradients
    include the full five-dimensional Gaia factor, not five marginal uncertainties.
    Combine signed reference columns before squaring, even for a group average.
    """
    A=H-B
    independent=A.multiply((sigma/np.sqrt(w[:,None])).ravel())
    factors=A@grad
    ref=(A@common)
    ref=(ref-ref.mean(axis=1,keepdims=True))/np.sqrt(ref.shape[1]-1)
    def parts(U,V,Z):
        def gram(x):
            return np.asarray(x.multiply(x).sum(axis=1)).ravel()
        return np.array([gram(U),gram(V),np.sum(Z**2,axis=1)]).reshape(3,-1,2).transpose(1,0,2)
    return parts(independent,factors,ref)


def error_summary(V):
    total=V.sum(axis=1)
    return dict(median_se=np.median(np.sqrt(total),axis=0),
                rms_se=np.sqrt(total.mean(axis=0)),mean_variance_by_part=V.mean(axis=0))


def bootstrap(a,group):
    """Paired ΔP68 under resampling of physical units, not individual visits."""
    rng=np.random.default_rng(SEED)
    ix=list(pd.Series(np.arange(len(group))).groupby(np.asarray(group)).indices.values())
    result=dict(groups=len(ix))
    if len(ix)>=5:
        draws=[]
        for row in rng.integers(0,len(ix),size=(BLOCKS,len(ix))):
            b=np.percentile(a[np.concatenate([ix[j] for j in row])],68,axis=0)
            draws.append(b[1:]-b[0])
        result['added_permuted_ci']=np.percentile(draws,[2.5,97.5],axis=0).T
    return result


def summary(values,labels,edges):
    r=np.stack([np.linalg.norm(x,axis=1) for x in values],axis=1)
    return dict(n=len(r),radial_quantiles=np.percentile(r,[16,50,68,95],axis=0).T,
                median_en=np.median(np.stack(values),axis=1),
                radial_edges=edges,counts=[np.histogram(x,edges)[0] for x in r.T],
                overflow=(r>edges[-1]).sum(axis=0),
                paired={k:bootstrap(r[:,1:],g) for k,g in labels.items()})


def injection(delta,xi,group):
    """Motion increment E=5, N=5*xi. xi is fixed by sky coordinates alone."""
    def estimates(j):
        e,n=delta[j].T
        X=np.column_stack([np.ones(len(j)),5*xi[j]])
        zero,gain=np.linalg.lstsq(X,n,rcond=None)[0]
        return [e.mean()/5,gain,e.mean()-5,zero]
    blocks=list(pd.Series(np.arange(len(group))).groupby(np.asarray(group)).indices.values())
    # Expose binned injection evidence, never a source position or an individual residual.
    edges=np.linspace(-5.,5.,21)
    recovered=np.linspace(-5.25,5.25,85)
    g=dict(response_bias=estimates(np.arange(len(delta))),origins=len(blocks),
           injection_edges=edges,recovery_edges=recovered,
           histogram=np.histogram2d(5*xi,delta[:,1],bins=[edges,recovered])[0],
           absolute_difference=np.percentile(abs(delta-np.column_stack((np.full(len(xi),5.),5*xi))),
                                             [50,68,95,100],axis=0))
    if len(blocks)>=5:
        sample=np.random.default_rng(SEED).integers(len(blocks),size=(BLOCKS,len(blocks)))
        g['ci']=np.percentile([estimates(np.concatenate([blocks[k] for k in row])) for row in sample],
                              [2.5,97.5],axis=0).T
    return g


def _contrast(f):
    """Reproduce v218 sampling and expose camera and anomalous-block sensitivity."""
    rng=np.random.default_rng(pairs.SEED)
    cells=f.groupby(['origin','kind'],sort=True,observed=True)
    nstars=cells.sid.nunique().sum()
    parts=[]
    for (o,k),a in cells:
        n=a.sid.nunique()
        if n<2:continue
        count=max(1,min(50000,int(1200000*n/nstars),int(3000000*n/len(f))))
        _,out=pairs._pairs(a,count,k=='APO/r',rng)
        for name,rows in out.items():
            if name.startswith('nsc'):
                c=rows[2:].sum(axis=0)
                if c[0]>0:
                    parts.append((name,o,k.split('/')[0],c[0],c[-1]))
    t=pd.DataFrame(parts,columns=['name','origin','camera','pairs','score'])
    def info(rows):
        block=rows.groupby('origin')[['pairs','score']].sum()
        x=block.score/block.pairs
        ans=dict(n=len(x),pairs=int(block.pairs.sum()),mean=x.mean(),median=x.median())
        if len(x)>=2:
            ans.update(range=[x.min(),x.max()],leave_one_mean=[(x.sum()-x.max())/(len(x)-1),
                           (x.sum()-x.min())/(len(x)-1)])
        if len(x)>=5:
            rng=np.random.default_rng(pairs.SEED)
            u=rng.choice(x.values,(480,len(x)))
            ans.update(median_ci=np.percentile(np.median(u,axis=1),[2.5,97.5]),
                       mean_ci=np.percentile(u.mean(axis=1),[2.5,97.5]))
        return ans
    return {k:dict(all=info(a),by_camera={c:info(b) for c,b in a.groupby('camera')})
            for k,a in t.groupby('name')}


def _slope(data,center,controls,target,dt,j,cov,corrected,shuffled,ref):
    """Propagate actual re-fit PM residuals vs time-matched Gaia, plus injections."""
    idx=np.flatnonzero(target)
    g=data.iloc[idx]
    f=g.drop_duplicates('sid')
    s=np.r_[np.flatnonzero(~g.sid.duplicated()),len(g)]
    sky=_basis(f)[:,0]
    p=np.zeros(len(f))
    for ids in f.groupby('origin',observed=True).indices.values():
        r=sky[ids]
        ra=np.arctan2(r[:,1].mean(),r[:,0].mean())
        along=r[:,1]*np.cos(ra)-r[:,0]*np.sin(ra)
        p[ids]=along/max(abs(along).max(),1.e-9)
    op=np.empty((len(g),2,2,2))
    scale=np.ones((len(data),2))
    truth=data[['dxe','dxn']].to_numpy(float)
    txy=truth+(j@data[['x','y']].to_numpy(float)[...,None]).squeeze(-1)
    rhs=controls.loc[f.sid]
    values=np.zeros((len(f),4,2))
    values[:,0]=rhs[['Je','Jn']].to_numpy(float)
    delta=np.empty((len(f),2))
    night=[]
    track=data.night.to_numpy()
    for h,(lo,hi) in enumerate(zip(s,s[1:])):
        z=idx[lo:hi]
        def fit(y):
            return old.trial(dt[z],y,cov[z],center,truth[z])
        for a,y in enumerate([txy[z],corrected[z],shuffled[z]]):
            obj,val,H=fit(y)
            values[h,a+1]=val
            if a<2:
                local=np.einsum('pni,nij->npj',H,j[z])
                op[lo:hi,a]=local
                scale[z,a]=obj.weight
                if a==1:
                    score=np.linalg.norm(local,axis=(1,2))*ref[z]
                    night.append(track[z[score.argmax()]])
        dx=(dt[z,None]-2015.5)*np.array([5.,5*p[h]])
        delta[h]=fit(corrected[z]+(j[z]@dx[...,None]).squeeze(-1))[1]-values[h,2]
    pm_check=np.max(np.abs(values[:,1]-rhs[['Te','Tn']].to_numpy(float)))
    assert pm_check<1.e-4,pm_check
    origin=f.origin.to_numpy()
    out=summary(values.transpose(1,0,2),dict(origin=origin,peak_night=night),np.linspace(0,25,51))
    out['max_T_pm_difference']=pm_check
    out['injection']=injection(delta,p,origin)
    k=np.repeat(np.arange(len(f)),np.diff(s))
    rows=2*k[:,None,None]+np.arange(2)[None,:,None]
    cols=2*idx[:,None,None]+np.arange(2)[None,None,:]
    m,n=np.broadcast_arrays(rows,cols)
    blocks=[sparse.csr_matrix((b.ravel(),(m.ravel(),n.ravel())),shape=(2*len(f),2*len(data)))
            for b in op.transpose(1,0,2,3)]
    group,org=pd.factorize(origin)
    count=np.bincount(group)
    U=sparse.csr_matrix((1./count[group],(group,np.arange(len(group)))),shape=(len(org),len(group)))
    out['means']=dict(origins=len(org),sizes=np.percentile(count,[10,50,90]),
                      radial_p68=[np.percentile(np.linalg.norm(U@x,axis=1),68)
                                  for x in values.transpose(1,0,2)])
    return out,blocks,sparse.kron(U,np.eye(2),format='csr'),scale,values


def _verify(stage,f,meta):
    base = replay.ROOTS[stage]/'private_join.parquet'
    assert digest(base)==meta['sign']['source']
    keys=['sid','observation_time','group','ra_deg','dec_deg']
    data=pd.read_parquet(base,columns=keys+['physical_id','detection_id','gid','component',
          'jx','jy','dxe','dxn'],filters=[('sample','=','test')],use_threads=False)
    data=data[data.sid.isin(f.sid)].copy()
    assert len(data)==len(f) and data.detection_id.is_unique and (data.component==0).all()
    for frame in (f,data):
        frame['_copy']=frame.groupby(keys,observed=True,sort=False).cumcount()
    v=f.merge(data,how='left',on=keys+['_copy'],validate='1:1')
    assert v.detection_id.notna().all() and v.gid.fillna('').ne('').all()
    assert v.r.lt(21).all() and v.groupby('sid').gid.nunique().eq(1).all()
    pm=D/f'private_{stage}_pm.parquet'
    assert digest(pm)==meta['sha'][0]
    ctl=pd.read_parquet(pm,filters=[('task','=','pm'),('sample','=','test')],
                        columns=['sid','physical_id','Te','Tn','Je','Jn','W','Tvisits'],
                        use_threads=False).set_index('sid',verify_integrity=True)
    assert ctl.Tvisits.sum()==len(v)
    np.testing.assert_array_equal(ctl.loc[v.sid].physical_id,v.physical_id)
    return v.sort_values(['sid','observation_time'],kind='stable').reset_index(drop=True),ctl


def _validation(stage,f,meta,dev_groups,dev_nights):
    f,ctl=_verify(stage,f,meta)
    target,anchor=split(f,dev_groups,dev_nights)
    # Multiple physical tracks tied to a common DR3 identity cannot split roles.
    conflict=f.gid.isin(f.gid[f.sid.isin(f.sid[target])])&anchor
    anchor &= ~conflict.to_numpy()
    assert not f.gid[anchor].isin(f.gid[target]).any()
    assert not f.sid[anchor].isin(f.sid[target]).any()
    root=D if stage=='extra' else replay.frozen.D
    file=root/'private_0_ref.parquet'
    assert digest(root/'field.json')==meta['sign']['field']
    sha=read_summary(root/'field.json')['components']['0']['private_table_sha']
    assert digest(file)==sha
    eligible=list(set(f.group[target])&set(f.group[anchor]))
    info=dict(sha=meta['sha'],join=meta['sign']['source'],reference=sha,eligible=len(eligible),
              sources=f.sid.nunique(),removed_ambiguous_anchor_visits=int(conflict.sum()))
    if not eligible:
        return info
    ref=pd.read_parquet(file,columns=['ra_deg','dec_deg','q','group'],
                        filters=[('group','in',eligible)],use_threads=False)
    sigma=np.sqrt(np.square(f[['raw_e','raw_n']].to_numpy(float))+2500)
    grad=np.stack(f.gradient).reshape(len(f),2,7)
    common=np.stack(f.common).reshape(len(f),48,2)
    assert np.isfinite(common).all() and np.isfinite(grad).all()
    inv=2./(np.sum(sigma**2,axis=1)+np.sum(grad**2,axis=(1,2))+common.var(1,ddof=1).sum(1))
    mat,perm,counts=predict(f,ref,target,anchor,inv)
    del ref
    info.update(counts)
    use=mat.getnnz(axis=1)[::2]>0
    info['support']=use.sum()
    if not use.any():
        return info
    g=f[use]
    info.update(corrected=g.sid.nunique(),nights=g.night.nunique(),observed=g.group.nunique(),
                fallback=int(target.sum()-use.sum()),tiles=g.origin.nunique())
    y=f[['x','y']].to_numpy(float)
    y1=y-(mat@y.ravel()).reshape(-1,2)
    y2=y-(mat@y[perm].ravel()).reshape(-1,2)
    from .astrometry import years
    from .coordinate_metric import forward_jacobian
    center=old.prod.CTX[1][0][0]
    j=forward_jacobian(f.ra_deg,f.dec_deg,center)
    cov=(j*sigma[:,None,:]**2)@j.transpose(0,2,1)
    truth=f[['dxe','dxn']].to_numpy(float)
    j0=np.linalg.solve(j,(f[['jx','jy']].to_numpy()-truth)[...,None]).squeeze(-1)
    labels=dict(night=g.night.to_numpy(),group=g.group.to_numpy(),origin=g.origin.to_numpy())
    pos=info['position']=summary([a[use] for a in [j0,y,y1,y2]],labels,np.linspace(0,220,56))
    pos['by_kind']={kind:dict(n=len(ids),radial_p68=[np.percentile(np.linalg.norm(z[ids],axis=1),68)
        for z in (j0,y,y1,y2)]) for kind,ids in g.groupby('kind',observed=True).groups.items()}
    pos['by_night_win']=float(np.mean([np.percentile(np.linalg.norm(y1[ids],axis=1),68)<
        np.percentile(np.linalg.norm(y[ids],axis=1),68) for ids in g.groupby('night',observed=True).groups.values()]))
    # Keep *all* original epochs including SDSS and unsupported rows for the PM.
    keep=f.sid.isin(g.sid).to_numpy()
    pm,h,U,weight,values=_slope(f,center,ctl,keep,years(f.observation_time),j,cov,
                 truth+(j@y1[...,None]).squeeze(-1),truth+(j@y2[...,None]).squeeze(-1),use)
    info['pm']=pm
    R=common.transpose(0,2,1).reshape(len(f)*2,48)
    grad=sparse.hstack([_source_gradient(grad[:,:,:2],f.sid),
                        _source_gradient(grad[:,:,2:],f.gid)],format='csr')
    ix=np.flatnonzero(np.repeat(use,2))
    P=sparse.csr_matrix((np.ones(len(ix)),(np.arange(len(ix)),ix)),shape=(len(ix),2*len(f)))
    pos['errors']={}
    pm['errors']={}
    pm['means']['errors']={}
    for i,key in enumerate(['T','added']):
        for out,H,s,x in [(pos,P,np.ones(len(f)),(y,y1)[i][use]),
                        (pm,h[i],weight[:,i],values[:,i+1]),
                        (pm['means'],U@h[i],weight[:,i],(U@values[:,i+1].ravel()).reshape(-1,2))]:
            B=H@mat if i else sparse.csr_matrix(H.shape)
            V=variance(H,B,sigma,grad,R,s)
            err=out['errors'][key]=error_summary(V)
            err['coverage']=np.mean(np.abs(x)<=np.sqrt(V.sum(1)),axis=0)
            if i:
                err['anchor_rms']=np.sqrt(variance(B,sparse.csr_matrix(H.shape),sigma,grad,R,s).sum(1).mean(0))
            elif out is pm:
                target_ids=f.sid[keep].drop_duplicates()
                prior=np.stack(ctl.loc[target_ids].W)[:,[0,3]]
                err['check_variance']=np.max(abs(prior-V.sum(1))/np.maximum(1.,prior))
                assert err['check_variance']<.0001,err
    return info


def _stage(stage):
    p=D/f'private_{stage}_visits.parquet'
    meta=read_summary(D/f'audit_{stage}.json')
    assert meta['sign']['base']==old.BASE and digest(p)==meta['sha'][1]
    f=pd.read_parquet(p,use_threads=False)
    return meta,f


def _historic(stage):
    meta,v=_stage(stage)
    return dict(sha=meta['sha'][1],contrasts=_contrast(v))


def run():
    """Return de-identified statistics only. Execute in a billed CPU allocation."""
    assert os.environ['SLURM_JOB_ID'] and digest(old.B/'v2.12/release.json')==old.BASE
    result=dict(code=digest(Path(__file__)),base=old.BASE,seed=SEED,
                methods=['J','T','T+differential','T+permuted'],parts=['native_W','source','reference'],
                radius=RADIUS,minimum=MINIMUM,maximum_exposures=LIMIT)
    meta,dev=_stage('dev')
    decam=dev[dev.kind.str.startswith('DECam/')]
    dev_groups=set(decam.group)
    dev_nights=set(decam.night)
    test,anchor=split(dev,set(),set())
    result['design']=dict(exposures=len(dev_groups),nights=len(dev_nights),
        median_anchors=dev[anchor].groupby('group',observed=True).sid.nunique().median(),
        target_visits=test.sum(),radius_deg=RADIUS)
    del dev,decam
    with old.ProcessPoolExecutor(4,mp_context=old.get_context('fork')) as pool:
        stages=('dev','new','fresh','extra')
        result['historic']=dict(zip(stages,pool.map(_historic,stages)))
    if getattr(old.prod,'CTX',None) is None:
        old.prod.setup(old.B)
    for stage in ['fresh','extra']:
        meta,f=_stage(stage)
        result[stage]=_validation(stage,f,meta,dev_groups,dev_nights)
        print('gaia audit',stage,result[stage].get('support',0),flush=True)
        del f
    return clean(result)
