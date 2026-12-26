"""P1. Frozen-mask, no-self-pair covariance on the sphere. Inputs are residuals."""
from concurrent.futures import ThreadPoolExecutor
import os
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import t as student
from .unified_model_v212 import clean

EDGES=np.array([0.,.05,.1,.25,.5,1.,2.,5.,10.])
CHORD=2*np.sin(np.deg2rad(EDGES)/2)
N=len(EDGES)-1
GROUPS=('origin','early','late')
PRIMARY=slice(1,4)
COUNTS=np.array([5,10,20,50,100,300])
RADII=np.array([.05,.1,.25,.5,1.])
SEED=216

def div(x,d):
    return np.divide(x,d,where=d>0,out=np.full(np.broadcast(x,d).shape,np.nan))

def unit(a,d):
    return np.c_[np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)]

def transport(a,d,b,f):
    """Parallel tangents, both oriented along the same directed great circle."""
    c=np.cos(b-a)
    s=np.sin(b-a)
    e=np.cos(f)*s
    n=np.cos(d)*np.sin(f)-np.sin(d)*np.cos(f)*c
    h=np.hypot(e,n)
    if not np.all(h>0):raise ValueError('coincident points have no bearing')
    return e/h,n/h,np.cos(d)*s/h,(np.sin(f)*np.cos(d)*c-np.cos(f)*np.sin(d))/h

def rotated(v,e,n):
    return e[:,None]*v[:,:,0]+n[:,None]*v[:,:,1],e[:,None]*v[:,:,1]-n[:,None]*v[:,:,0]

def grouped_sum(x,code,length):
    return np.column_stack([np.bincount(code,weights=w,minlength=length) for w in x.T])

def cluster(total,by,base=0):
    """Here by[g] includes each pair touching g just once even if both endpoints belong to g."""
    count=by[...,0]
    n=(count>0).sum(axis=0)
    remaining=total-by
    loo=div(remaining[...,1:],remaining[...,:1])
    neff=div(count.sum(0)**2,(count*count).sum(0))
    ok=(count>0)&(remaining[...,0]>0)
    valid=(ok.sum(0)==n)&(n>=5)
    p=div(total[...,1:],total[...,:1])
    point=np.stack([p,p-p[:,[base]],abs(p)-abs(p[:,[base]])],axis=-1)
    x=np.stack([loo,loo-loo[:,:,[base]],abs(loo)-abs(loo[:,:,[base]])],axis=-1)
    w=ok[:,:,None,None]
    mean=div(np.where(w,x,0.).sum(0),n[:,None,None])
    f=np.sqrt(np.maximum(0,1-div(1.,n)))*student.ppf(.975,np.maximum(1,n-1))
    width=np.sqrt(np.where(w,(x-mean)**2,0.).sum(0))*f[:,None,None]
    width[~valid]=np.nan
    ci=np.stack([point-width,point+width],axis=-1)
    return dict(groups=n,effective=neff,ci=ci[:,:,0],delta=ci[:,:,1],abs_delta=ci[:,:,2])

def sum_primary(x):
    return np.concatenate([x,x[...,PRIMARY,:].sum(axis=-2,keepdims=True)],axis=-2)

def main_blocks(r,labels,gindex=None,comparison='G',midpoint=None):
    """Delete both endpoints for angular-pair group uncertainty."""
    result={}
    for key,p in labels.items():
        out=cluster(sum_primary(r),sum_primary(p))
        result[key]=dict(main={k:v[-1] for k,v in out.items()},bins={k:v[:-1] for k,v in out.items()})
        if gindex is not None:
            alt=cluster(sum_primary(r)[-1:],sum_primary(p)[:, -1:],gindex)
            result[key]['vs_'+comparison]={k:v[-1] for k,v in alt.items()}
        if midpoint is not None:
            # Always take a paired linear contrast inside the delete-group estimate.
            def contrast(z):
                main=sum_primary(z)[...,-1:,:]
                left,other,target=np.moveaxis(main[...,1:][...,list(midpoint)],-1,0)
                return np.stack([main[...,0],target-.5*(left+other)],axis=-1)
            v=contrast(r)
            result[key]['midpoint']=dict(estimate=div(v[0,1],v[0,0]).item(),
                                         ci=cluster(v,contrast(p))['ci'][0,0])
    return result

def prepare(f,modes):
    a,d=np.deg2rad(f[['ra','dec']].to_numpy(float)).T
    y=f[[m+b for m in modes for b in 'en']].to_numpy(float).reshape(len(f),len(modes),2)
    if not (np.isfinite(y).all() and np.isfinite(a+d).all()):
        raise ValueError('non-finite astrometric values in the paired readout')
    u=unit(a,d)
    tree=cKDTree(u)
    z=y-y.mean(0)
    return dict(a=a,d=d,y=y,z=z,u=u,tree=tree,f=f)

def exact_check(x,y,auto):
    """Compare KD support and transported dots to a 3D, all-pairs calculation."""
    a,d=x['a'][:80],x['d'][:80]
    b,f=y['a'][:80],y['d'][:80]
    p,q=x['u'][:80],y['u'][:80]
    A,B=x['y'][:80],y['y'][:80]
    def global_vec(l,r,g):
        e=np.c_[-np.sin(l),np.cos(l),np.zeros(len(l))]
        n=np.c_[-np.cos(l)*np.sin(r),-np.sin(l)*np.sin(r),np.cos(r)]
        return e[:,None,:]*g[:,:,[0]]+n[:,None,:]*g[:,:,[1]]
    v,w=global_vec(a,d,A),global_vec(b,f,B)
    chord=np.linalg.norm(p[:,None,:]-q[None,:,:],axis=2)
    mask=(chord>0)&(chord<CHORD[-1])
    i,j=np.nonzero(np.triu(mask,1) if auto else mask)
    out=cKDTree(p).sparse_distance_matrix(cKDTree(q),CHORD[-1],output_type='ndarray')
    good=(out['v']>0)&(out['v']<CHORD[-1])
    if auto:good&=out['i']<out['j']
    np.testing.assert_array_equal(np.sort(out['i'][good]*80+out['j'][good]),i*80+j)
    if not len(i):return dict(n=0)
    e,n,h,k=transport(a[i],d[i],b[j],f[j])
    t1,t2=rotated(A[i],e,n)
    u1,u2=rotated(B[j],h,k)
    vq=np.einsum('nmi,ni->nm',v[i],q[j])
    wp=np.einsum('nmi,ni->nm',w[j],p[i])
    ref=(v[i]*w[j]).sum(-1)-vq*wp/(1+(p[i]*q[j]).sum(-1))[:,None]
    scaled=abs(ref-t1*u1-t2*u2)/(1+np.linalg.norm(v[i],axis=-1)*np.linalg.norm(w[j],axis=-1))
    assert scaled.max()<1e-6
    return dict(n=len(i),relative_max=scaled.max())

def pairchunks(x,y,auto,rng,limit):
    """Bernoulli inclusion independent of residuals, identical for every mode."""
    a=x['u']
    b=y['tree']
    total=x['tree'].count_neighbors(b,CHORD[-1])
    approx=(total-len(a))//2 if auto else total
    rate=min(1.,limit/max(1,approx))
    # ~100k candidate edges per dense slab. Do not save source pairs.
    stride=max(8,min(768,120000//len(y['u'])))
    for start in range(0,len(a),stride):
        v=cKDTree(a[start:start+stride]).sparse_distance_matrix(b,CHORD[-1],output_type='ndarray')
        i,j,u=v['i']+start,v['j'],v['v']
        good=(u>0)&(u<CHORD[-1])
        if auto:good&=i<j
        total=int(good.sum())
        if rate<1.:good&=rng.random(len(i))<rate
        yield i[good],j[good],np.searchsorted(CHORD,u[good],side='right')-1,total,rate

def pairs(x,y,auto,seed,limit=1500000,gindex=None,keep=False,*,comparison='G',midpoint=None):
    k=x['y'].shape[1]
    rng=np.random.default_rng(seed)
    shuffle=x['z'][rng.permutation(len(x['z']))]
    other=shuffle if auto else y['z'][rng.permutation(len(y['z']))]
    attrs={}
    by={}
    for name in GROUPS:
        labels=pd.concat([x['f'][name],y['f'][name]],ignore_index=True)
        labels=labels.astype('string').fillna('missing')
        pos,keys=pd.factorize(labels)
        attrs[name]=(pos[:len(x['f'])],pos[len(x['f']):])
        by[name]=np.zeros((len(keys),N,1+k))
    center_by={name:np.zeros_like(p) for name,p in by.items() if name=='origin'}
    total=np.zeros((N,1+k))
    extra=np.zeros((N,5*k+3))
    scan=np.zeros((N,2*k))
    nall=0
    for i,j,b,nt,p in pairchunks(x,y,auto,rng,limit):
        nall+=nt
        if not len(i):continue
        e,n,h,m=transport(x['a'][i],x['d'][i],y['a'][j],y['d'][j])
        v,w=rotated(x['y'][i],e,n)
        r,s=rotated(y['y'][j],h,m)
        pa,pe=v*r,w*s
        dot=pa+pe
        z,t=rotated(x['z'][i],e,n)
        u,l=rotated(y['z'][j],h,m)
        centered=z*u+t*l
        a1,a2=rotated(shuffle[i],e,n)
        b1,b2=rotated(other[j],h,m)
        shuffled=a1*b1+a2*b2
        east=(abs(e)>=abs(n)).astype(float)
        raw=np.c_[np.ones(len(i)),dot]
        total+=grouped_sum(raw,b,N)
        for name,(li,lj) in attrs.items():
            a,c=li[i],lj[j]
            length=len(by[name])*N
            vals=grouped_sum(raw,a*N+b,length)
            g=a!=c
            vals+=grouped_sum(raw[g],c[g]*N+b[g],length)
            by[name]+=vals.reshape(by[name].shape)
            if name in center_by:
                centered_raw=np.c_[raw[:,0],centered]
                vc=grouped_sum(centered_raw,a*N+b,length)
                vc+=grouped_sum(centered_raw[g],c[g]*N+b[g],length)
                center_by[name]+=vc.reshape(by[name].shape)
        same=attrs['early'][0][i]==attrs['early'][1][j]
        scan+=grouped_sum(np.c_[dot*same[:,None],dot*(~same[:,None])],b,N)
        extra+=grouped_sum(np.c_[pa,pe,centered,shuffled,dot*east[:,None],east,
                   attrs['early'][0][i]==attrs['early'][1][j],
                   attrs['late'][0][i]==attrs['late'][1][j]],b,N)
    table=sum_primary(total)
    q=sum_primary(extra)
    n=table[:,0]
    f=div(table[:,1:],n[:,None])
    parallel,perpendicular,centered,shuffle_avg=[div(a,n[:,None]) for a in np.split(q[:,:4*k],4,axis=1)]
    east=q[:,4*k:5*k]
    ne=q[:,5*k,None]
    parts=main_blocks(total,by,gindex,comparison,midpoint)
    centered_total=np.c_[total[:,0],extra[:,2*k:3*k]]
    centered_origin=main_blocks(centered_total,center_by,gindex,comparison,midpoint)['origin']
    scan=sum_primary(scan)
    ns=q[:,-2,None]
    answer=dict(possible=nall,probability=p,weight=1/p,n=n.astype(int),raw=f,
              centered=centered,shuffle_centered=shuffle_avg,parallel=parallel,perpendicular=perpendicular,
              east=div(east,ne),north=div(table[:,1:]-east,n[:,None]-ne),east_n=ne[:,0].astype(int),
              same_scan_dot=div(scan[:,:k],ns),different_scan_dot=div(scan[:,k:],n[:,None]-ns),
              same_early=div(q[:,-2],n),same_late=div(q[:,-1],n),
              errors=parts,centered_origin=centered_origin,check=exact_check(x,y,auto))
    return (answer,center_by['origin']) if keep else answer



def populations(x,angular,by):
    """Uniform disk extrapolation, using the observed angular-pair traces only once."""
    rng=np.random.default_rng(SEED)
    a=rng.uniform(0,2*np.pi,size=(2,50000))
    r=np.sqrt(rng.random((2,50000)))
    separation=np.hypot(np.diff(r*np.sin(a),axis=0),np.diff(r*np.cos(a),axis=0)).ravel()
    trace=(x['z']**2).sum(-1).mean(0)
    zeropoint=x['y'].mean(0)
    ci=[]
    co=np.asarray(angular['centered'])[:N]
    totals=np.asarray(angular['n'][:N])[:,None]
    centered_bulk=np.nan_to_num(co)*totals
    loo=div(centered_bulk-by[:,:,1:],totals-by[:,:,[0]])
    # Same-aperture comparison for NGC 5466, assuming uniform area in target annulus.
    annular=np.sqrt(.075**2+(.210**2-.075**2)*r*r)
    ds=np.hypot(np.diff(annular*np.sin(a),axis=0),np.diff(annular*np.cos(a),axis=0)).ravel()
    for radius in list(RADII)+[.21]:
        offsets=ds if radius==.21 else radius*separation
        w=np.histogram(offsets,EDGES)[0]/len(separation)
        use=w>0
        common=w[use]@co[use]
        independent=trace-common
        prediction=np.maximum(0.,common+independent/COUNTS[:,None])
        prediction[(common+independent/COUNTS[:,None])<0.]=np.nan
        valid=(by[:,use,0].sum(axis=1)>0)
        m=valid.sum()
        ci_common=None
        if m>=5:
            drop=np.einsum('ijk,j->ik',loo[valid][:,use],w[use])
            width=np.sqrt(m-1)*student.ppf(.975,m-1)*drop.std(axis=0)
            ci_common=np.stack([common-width,common+width],axis=-1)
        ci.append(dict(radius=radius,inner=.075 if radius==.21 else 0,weights=w,common=common,individual=independent,
                       counts=COUNTS,common_ci=ci_common,n_origin=m,trace=prediction,zero=zeropoint,source_trace=trace))
    return ci

def split(x,seed):
    """Equal-weight blocks, unweighted sources; splitting is never counted as replication."""
    rng=np.random.default_rng(seed)
    rows=[]
    summary={}
    y=x['y']
    means=y.mean(0)
    for i in x['f'].groupby('origin').indices.values():
        n=len(i)
        if n<15:continue
        z=y[i]
        order=np.stack([rng.permutation(n) for _ in range(32)])
        h,l=np.split(z[order],[n//2],axis=1)
        half=h.mean(1)
        rest=l.mean(1)
        ah,bh=np.median(h,axis=1),np.median(l,axis=1)
        # Projection onto the mean pointing only for aggregate map placement.
        a,b,c=x['u'][i].mean(0)
        rows.append(dict(n=n,ra=round(np.rad2deg(np.arctan2(b,a))%360,3),
           dec=round(np.rad2deg(np.arctan2(c,np.hypot(a,b))),3),
           med=np.median(z,axis=0),mean=z.mean(0),noise=z.var(0,ddof=1)/n,
           half=(half*rest).sum(2).mean(0),center=((half-means)*(rest-means)).sum(2).mean(0),
           robust=(ah*bh).sum(2).mean(0),robust_center=((ah-means)*(bh-means)).sum(2).mean(0)))
    summary.update(n=len(y),cells=len(rows),mean=means,zero=np.median(y,axis=0),rows=rows)
    if rows:
        med=np.stack([r['med'] for r in rows])
        summary['rms']=np.sqrt((med*med).sum(2).mean(0))
        summary['rms_center']=np.sqrt(((med-means)**2).sum(2).mean(0))
        summary['rms_noise']=np.sqrt(np.mean([q['noise'] for q in rows],axis=0).sum(1))
        summary['med_var']=med.var(axis=0)
        summary['mean_of_medians']=med.mean(0)
        for key in ('center','half','robust','robust_center','noise'):
            z=np.stack([r[key] for r in rows])
            summary[key]=z.mean(0)
            if len(z)>=5 and key!='noise':
                rng=np.random.default_rng(SEED)
                rep=z[rng.integers(len(z),size=(480,len(z)))].mean(1)
                summary[key+'_ci']=np.percentile(rep,[2.5,97.5],axis=0)
                summary[key+'_delta']=np.percentile(rep-rep[:,[0]],[2.5,97.5],axis=0)
    return summary

def run(df,modes,stage,*,comparison='G',midpoint=None):
    """Main input has passed strict complete member support; joint all plus held."""
    modes=list(modes)
    assert modes[0]=='J' and df.sid.is_unique and not df[['ra','dec']].isna().any().any()
    replay={}
    matrix=[m+b for m in modes for b in 'en']
    for k,g in df.groupby('sample'):
        z=g.groupby('origin')
        m=z[matrix].median()[z.size()>=15].to_numpy().reshape(-1,len(modes),2)
        replay[k]=dict(n=len(g),cells=len(m),rms=np.sqrt((m*m).sum(2).mean(0)) if len(m) else None)
    h=df[df['mode'].eq('joint_multi_epoch')|df['sample'].eq('held')].sort_values('sid')
    samples={k:g for k,g in h.groupby('sample') if len(g)}
    data={}
    if 'QSO' in samples:
        q=samples['QSO']
        for l in [21,22,23]:
            samples['Q'+str(l)]=q[q.r.between(l,min(l+1,23.5),inclusive='left')]
        samples['Q']=q[q.r.between(21,23,inclusive='left')]
    for k,g in list(samples.items()):
        if k in ['HLC','GPS1+']:
            for l in [21,22]:samples[k+str(l)]=g[g.r.between(l,l+1,inclusive='left')]
            samples[k]=g[g.r.between(21,23,inclusive='left')]
    for k,g in samples.items():
        if len(g)>1:data[k]=prepare(g,modes)
    specs=[('QQ','Q','Q'),('Qgal','Q','held'),('QGaia','Q','test'),
           ('gal','held','held'),('Gaia','test','test'),('Q21','Q21','Q21'),('Q22','Q22','Q22'),
           ('HLC','HLC','HLC'),('GPS1+','GPS1+','GPS1+'),('Q23','Q23','Q23')]
    if not str(stage).endswith('3'):
        for k in ['HLC21','HLC22','GPS1+21','GPS1+22']:specs.append((k,k,k))
    def process(z):
        j,(name,a,b)=z
        if a not in data or b not in data:return name,{'possible':0}
        x,y=data[a],data[b]
        ans,by=pairs(x,y,a==b,SEED+j,keep=True,limit=1500000 if j<3 else 500000,
                  gindex=modes.index(comparison) if comparison in modes else None,comparison=comparison,midpoint=midpoint)
        if a==b:ans['population']=populations(x,ans,by)
        return name,ans
    ncpu=int(os.environ.get('SLURM_CPUS_PER_TASK','16'))
    with ThreadPoolExecutor(max_workers=min(10,max(1,ncpu//2))) as pool:
        result=dict(pool.map(process,enumerate(specs)))
    maps={k:split(x,SEED) for k,x in data.items()}
    return clean(dict(stage=stage,methods=modes,edges=EDGES,primary=[.05,.5],replay=replay,
                      fields=maps,pairs=result))
