"""One anchored galaxy residual field. Never change the archived solution or its gauge."""
from concurrent.futures import ThreadPoolExecutor,ProcessPoolExecutor
from multiprocessing import get_context
import os, sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix

from .coordinate_metric import sky_basis,forward_jacobian
from .io import read_summary,digest,save_json

B=Path(os.environ.get('PSCRATCH','.'))/'deep-proper-motion'
D=B/'v2.17'
STRIDE=3600*1801
HALO=.30
TAGS=['QSO','test','held','HLC','GPS1+','cluster']
LOOKUP={}


def rotation(a,b):
    """Cosine and sine of parallel transport from triad a to b along short arc."""
    def dot(u,v):
        return np.einsum('ni,ni->n',u,v)
    x=a[:,1]-(dot(a[:,1],b[:,0])/(1.+dot(a[:,0],b[:,0])))[:,None]*(a[:,0]+b[:,0])
    return dot(x,b[:,1]),dot(x,b[:,2])


def corners(ra,dec,gi,shift=0.):
    x,y=(ra-shift)*10.,(dec-shift)*10.
    i,j=np.floor(x).astype('int64'),np.floor(y).astype('int64')
    assert np.all((j>=-900)&(j<900))
    dx,dy=x-i,y-j
    for p,q in [(0,0),(1,0),(0,1),(1,1)]:
        yield gi.astype('int64')*STRIDE+((i+p)%3600)*1801+j+q+900,(dx if p else 1-dx)*(dy if q else 1-dy)


def nodes(keys,shift=0.):
    return sky_basis((keys%STRIDE//1801)/10+shift,(keys%1801-900)/10+shift)


def interpolate(ra,dec,gi,keys,vals,shift=0.):
    result=np.zeros((len(gi),vals.shape[1],2))
    v=sky_basis(ra,dec)
    for k,w in corners(ra,dec,gi,shift):
        i=np.searchsorted(keys,k)
        assert np.array_equal(keys[i],k)
        c,s=rotation(nodes(k,shift),v)
        u=vals[i]
        result[:,:,0]+=(w*c)[:,None]*u[:,:,0]-(w*s)[:,None]*u[:,:,1]
        result[:,:,1]+=(w*s)[:,None]*u[:,:,0]+(w*c)[:,None]*u[:,:,1]
    return result


def kernel(a,b,q,r,draw=None,mass=None):
    """Individual reference weights act jointly on numerator and denominator.
    a: knot triads; b: galaxy triads; r: E/N residual. No pseudo-observation noise.
    """
    size=(len(a),len(b))
    pairs=cKDTree(a[:,0]).sparse_distance_matrix(cKDTree(b[:,0]),
              2*np.sin(np.deg2rad(HALO/2)),output_type='coo_matrix')
    d=np.rad2deg(2*np.arcsin(pairs.data*.5))
    i,j=pairs.row,pairs.col
    w=q[j]*np.maximum(0.,1.-(d/HALO)**2)**2
    c,s=rotation(b[j],a[i])
    def mat(weights):
        return csr_matrix((weights,(i,j)),shape=size)
    h,u,v=mat(w),mat(w*c),mat(w*s)
    def weighted(y):
        return np.stack((u@y[...,0]-v@y[...,1],v@y[...,0]+u@y[...,1]),axis=-1)
    strength=np.asarray(h.sum(axis=1)).ravel()
    z=weighted(r)/(strength+1/900.)[:,None]
    if draw is None:return z
    vals=weighted(draw)/((h@mass)+1/900.)[:,:,None]
    vals-=vals.mean(axis=1,keepdims=True)
    return np.concatenate((z[:,None],vals),axis=1),strength


def surface(ref,targets,shift=0.):
    """Recompute the same knots from a cut window; no reference draws needed here."""
    codes,groups=pd.factorize(targets.group)
    ra,dec=targets.ra_deg.to_numpy(),targets.dec_deg.to_numpy()
    keys=np.unique(np.concatenate([k for k,w in corners(ra,dec,codes,shift)]))
    ids=ref.groupby('group',observed=True,sort=False).indices
    y=ref[['e','n']].to_numpy()
    a,b,q=ref.ra_deg.to_numpy(),ref.dec_deg.to_numpy(),ref.q.to_numpy()
    val=np.zeros((len(keys),1,2))
    limits=np.searchsorted(keys,np.arange(len(groups)+1)*STRIDE)
    for n,g in enumerate(groups):
        if g not in ids:continue
        j=ids[g]
        sl=slice(limits[n],limits[n+1])
        val[sl,0]=kernel(nodes(keys[sl],shift),sky_basis(a[j],b[j]),q[j],y[j])
    return interpolate(ra,dec,codes,keys,val,shift)[:,0]


def prepare_lookup(k):
    if k in LOOKUP:return
    info=read_summary(D/'field.json')['components'][str(k)]
    files=[D/f'private_{k}_{x}.npy' for x in ('keys','nodes')]
    assert list(map(digest,files))==info['sha']
    LOOKUP[k]=tuple(np.load(f,mmap_mode='r') for f in files)


def lookup(g,k):
    out=interpolate(g.ra_deg.to_numpy(),g.dec_deg.to_numpy(),g.gi0.to_numpy(int),*LOOKUP[k])
    return out[:,0],out[:,1:]


def subtract_mean(w,starts,v,grp):
    # Two-component normal equations, all perturbations use identical IRLS weights.
    norm=np.add.reduceat(w,starts,axis=0)
    rhs=np.add.reduceat(w@v,starts,axis=0)
    return v-(np.linalg.inv(norm)@rhs)[grp]


def references(lohi):
    """Recover all observations of each selected galaxy *before* retaining useful groups."""
    from .stellar_network_v215 import design
    lo,hi=lohi
    item=PHOT.iloc[lo:hi]
    rid=item.rid.to_numpy(int)
    lengths=PTR[rid+1]-PTR[rid]
    starts=lengths.cumsum()-lengths
    ix=np.repeat(np.arange(len(item)),lengths)
    rows=np.arange(len(ix))+(PTR[rid]-starts)[ix]
    group=GROUPS[rows]
    ra,dec,col=[item[key].to_numpy(float) for key in ('ra','dec','gi')]
    basis=forward_jacobian(ra,dec,MODEL[0])
    inv=np.linalg.inv(basis)[ix]
    prec=PREC[rows][:,[0,1,1,2]].reshape(-1,2,2)
    robust=ROBUST[rows]
    w=prec*robust[:,None,None]
    t=design(ra[ix],dec[ix],col[ix],ZEN[group],MODEL[0])
    point=VALUES[rows]-MODEL[2][group]
    delta=-MODEL[3][group]-t[:,None]*COEF[group,:,None]
    full=np.concatenate((point[...,None],delta.transpose(0,2,1)),axis=2)
    r=(inv@subtract_mean(w,starts,full,ix)).transpose(0,2,1)
    cov=(inv@np.linalg.inv(prec))@inv.transpose(0,2,1)
    q=2.*robust/(cov[:,0,0]+cov[:,1,1])
    keep=USE[group]
    idx=ix[keep]
    mass=ETA[lo:hi][idx]
    draw=(r[keep,1:]+r[keep,:1])*mass[:,:,None]
    assert np.isfinite(draw).all() and np.all(q>0)
    # Files store only restricted trial intermediates, not a new master reference.
    pos=slice(START[lo],START[lo]+len(draw))
    assert pos.stop==START[hi]
    DATA[pos]=np.column_stack((idx+lo,group[keep],q[keep],r[keep,0]))
    DRAW[pos]=draw
    return len(draw)

def evaluate(g):
    i,j=np.searchsorted(KEYS,np.array([g,g+1],dtype='int64')*STRIDE)
    left,right=BREAKS[g:g+2]
    if right==left:return
    ii=ORDER[left:right]
    a=DATA[ii]
    ids=a[:,0].astype('int64')
    b=sky_basis(RA[ids],DEC[ids])
    # Bound the largest single-run query by strip size, not the number of target visits.
    y=DRAW[ii]
    w=ETA[ids]
    for x in range(i,j,160):
        st=slice(x,min(x+160,j))
        z,q=kernel(nodes(KEYS[st]),b,a[:,2],a[:,3:5],y,w)
        NODES[st]=z
        STRENGTH[st]=q


def parallel(call,items,n):
    with ProcessPoolExecutor(n,mp_context=get_context('fork')) as pool:
        for i,_ in enumerate(pool.map(call,items)):
            if i and i%2500==0:print('blocks',i,flush=True)


def restrict(p,keys):
    # A superset for edge shifts as well. No rectangular cut across the RA origin.
    loc=nodes(np.unique(keys%STRIDE))[:,0]
    tree=cKDTree(loc)
    radius=2*np.sin(np.deg2rad(.49)/2)
    chosen=[]
    for i in range(0,len(p),500000):
        sub=p.iloc[i:i+500000]
        finite=np.isfinite(sub.ra)&np.isfinite(sub.dec)
        sub=sub[finite]
        x=sky_basis(sub.ra.to_numpy(),sub.dec.to_numpy())[:,0]
        near=tree.query(x,distance_upper_bound=radius,workers=8)[0]
        chosen.append(sub.iloc[np.flatnonzero(np.isfinite(near))])
    return pd.concat(chosen).sort_values('rid').reset_index(drop=True)


def shared(shape,kind='f8'):
    import multiprocessing as mp
    return np.frombuffer(mp.RawArray('d' if kind=='f8' else 'f',int(np.prod(shape))),dtype=kind).reshape(shape)


def component(k,t):
    global KEYS,PHOT,MODEL,USE,PTR,GROUPS,PREC,VALUES,ROBUST,ZEN,COEF,ETA,START,DATA,DRAW
    global ORDER,BREAKS,NODES,STRENGTH,RA,DEC
    from .stellar_network_v215 import exposure_table,prod,clean
    from .zero_point import read_checkpoint
    folder=B/f'v2.12/production/reference/component-{k:04d}'
    check=folder/'checkpoints'
    signed=read_summary(B/'v2.12/production/reference.json')['components'][k]['inputs']
    assert digest(folder/'private_numeric_binding.json')==signed['numeric_sha256']
    assert signed['seed']==45116+k and signed['bootstrap_draws']==48
    MODEL=prod.CTX[1][k]
    photo=B/f'v2.10/active/{k}/sources.parquet'
    assert digest(photo)==read_summary(B/f'v2.10/response_{k}.json')['ticket']['sources']
    np.testing.assert_array_equal(MODEL[1].to_numpy(),np.load(folder/'names.npy'))
    codes=MODEL[1].get_indexer(t.group)
    np.testing.assert_array_equal(codes,t.gi0.to_numpy())
    KEYS=np.unique(np.concatenate([v for v,_ in corners(t.ra_deg.to_numpy(),t.dec_deg.to_numpy(),codes)]))
    print('component',k,len(t),'visits',len(KEYS),'nodes',flush=True)
    PHOT=restrict(pd.read_parquet(photo,columns=['rid','ra','dec','gi']),KEYS)
    assert PHOT.rid.is_unique
    print('selected references',len(PHOT),flush=True)
    binding=read_summary(folder/'private_numeric_binding.json')['files']
    with ThreadPoolExecutor(5) as pool:
        tests=[pool.submit(digest,folder/f) for f in binding]
        ROBUST=read_checkpoint(check/'robust.npz')['weight']
        assert [x.result() for x in tests]==list(binding.values())
    PTR,GROUPS,PREC,VALUES=[np.load(folder/(x+'.npy'),mmap_mode='r') for x in ('ptr','groups','precision','values')]
    USE=np.zeros(len(MODEL[1]),bool)
    USE[codes]=True
    e=exposure_table(B/'v2.10').reindex(MODEL[1])
    ZEN=e[['zx','zy','zz']].fillna(0.).to_numpy(float)
    COEF=np.zeros((len(e),48))
    model=prod.CTX[2]
    for i,(kind,term,role) in enumerate(model['terms']):
        if role=='galaxy':
            COEF[e.kind.eq(kind).to_numpy()]=np.asarray(model['reference_shift'])[:,i]
    rng=np.random.default_rng(signed['seed'])
    rid=PHOT.rid.to_numpy(int)
    length=PTR[rid+1]-PTR[rid]
    assert (length>=2).all()
    START=np.zeros(len(rid)+1,dtype='int64')
    tasks=[]
    for lo in range(0,len(rid),6000):
        hi=min(lo+6000,len(rid))
        ids=rid[lo:hi]
        count=length[lo:hi]
        starts=np.cumsum(count)-count
        rows=np.repeat(PTR[ids]-starts,count)+np.arange(count.sum())
        START[lo+1:hi+1]=np.add.reduceat(USE[GROUPS[rows]].astype('int64'),starts)
        tasks.append((lo,hi))
    START=START.cumsum()
    print('active visits',START[-1],flush=True)
    ETA=np.empty((len(rid),48),dtype='f4')
    for i in range(48):
        ETA[:,i]=rng.exponential(size=len(PTR)-1)[rid]
    DATA=shared((START[-1],5))
    DRAW=shared((START[-1],48,2),'f4')
    cores=int(os.environ['SLURM_CPUS_PER_TASK'])//2
    parallel(references,tasks,min(12,cores))
    del ROBUST,VALUES,PREC,GROUPS
    print('residuals complete',flush=True)
    RA,DEC=PHOT.ra.to_numpy(),PHOT.dec.to_numpy()
    gi=DATA[:,1].astype(int)
    ORDER=np.argsort(gi,kind='stable')
    BREAKS=np.r_[0,np.bincount(gi,minlength=len(USE)).cumsum()]
    NODES=shared((len(KEYS),49,2),'f4')
    STRENGTH=shared((len(KEYS),))
    parallel(evaluate,sorted(np.flatnonzero(USE),key=lambda g:BREAKS[g]-BREAKS[g+1]),min(24,cores))
    assert np.isfinite(NODES).all()
    files=[D/f'private_{k}_{x}.npy' for x in ('keys','nodes')]
    for f,y in zip(files,(KEYS,NODES)):np.save(f,y)
    info=dict(sha=list(map(digest,files)),reference=digest(folder/'adopted.npz'),
              weight=digest(check/'robust.sha256'),nref=len(rid),nref_visits=int(START[-1]),
              groups=int(sum(USE)),knots=len(KEYS),no_support=int(sum(STRENGTH==0)),
              shrinkage=np.percentile(STRENGTH/(STRENGTH+1/900),[5,50,95]),
              offset_mas=np.percentile(np.linalg.norm(NODES[:,0],axis=1),[50,95,99]),
              se_mas=np.percentile(NODES[:,1:].std(axis=1,ddof=1),[50,95],axis=0))
    idx=DATA[:,0].astype(int)
    table=pd.DataFrame(dict(ra_deg=RA[idx],dec_deg=DEC[idx],sid=rid[idx],
                            group=pd.Categorical.from_codes(gi,categories=MODEL[1]),
                            q=DATA[:,2],e=DATA[:,3],n=DATA[:,4]))
    dest=D/f'private_{k}_ref.parquet'
    table.to_parquet(dest,index=False)
    info['private_table_sha']=digest(dest)
    save_json(D/f'component_{k}.json',clean(info))
    print('surface',k,info,flush=True)
    del DRAW,ETA,DATA,NODES,ORDER


def edge():
    from . import stellar_edges_v217 as edges
    tables=[]
    for k,v in read_summary(D/'field.json')['components'].items():
        f=D/f'private_{k}_ref.parquet'
        assert v['private_table_sha']==digest(f)
        tables.append(pd.read_parquet(f))
    ref=pd.concat(tables,ignore_index=True)
    prev=B/'v2.16/private_dev_fit.parquet'
    assert digest(prev)==read_summary(B/'v2.16/dev_fit.json')['sha']
    ids=pd.read_parquet(prev,columns=['sid']).sid
    src=B/'v2.15/expanded/private_join.parquet'
    targets=pd.read_parquet(src,filters=[('sample','in',edges.old.TAGS)])
    report=edges.run(ref,targets[targets.sid.isin(ids)],'dev')
    save_json(D/'edges.json',report)
    print('edge fields',len(report['fields']),flush=True)


def run():
    from .stellar_network_v215 import BASE,prod
    assert os.environ['SLURM_JOB_ID'] and digest(B/'v2.12/release.json')==BASE
    prod.setup(B)
    entries=[B/'v2.15/expanded',B/'v2.16/new',D/'fresh']
    inputs=[read_summary(p)[s] for p,s in [(B/'v2.16/dev_net.json','source'),(B/'v2.16/new_net.json','source'),(D/'intake.json','sha')]]
    paths=[x/'private_join.parquet' for x in entries]
    assert list(map(digest,paths))==inputs
    if 'edge' not in sys.argv:
        data=pd.concat([pd.read_parquet(p,columns=['ra_deg','dec_deg','gi0','group','component'],
                    filters=[('sample','in',TAGS)]) for p in paths],ignore_index=True)
        c={}
        for k,g in data.groupby('component'):
            component(int(k),g)
            c[str(k)]=read_summary(D/f'component_{k}.json')
        save_json(D/'field.json',dict(components=c,sources=inputs,base=BASE,code=digest(Path(__file__)),
                    protocol=digest(Path('docs/protocol_v217.md'))))
    if 'matrix' not in sys.argv:edge()


if __name__=='__main__':
    from .unified_model_v212 import clean
    run()
