"""Frozen label, matched robust refits. Run on allocated compute nodes only."""
import sys,os,time,hashlib
from .coordinate_metric import forward_jacobian
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import null_space
from scipy import sparse as sp
from .stellar_lock_v220 import D,B,old,archive,frozen,read_summary,digest,save_json,clean,sign,key
from .stellar_replay_v219 import grid
from .unified_model_v212 import design
from .astrometry import project,years
from .stellar_graph_v214 import kernels

BANDS=['DECam/g','DECam/r','DECam/z']
CORE=np.array([0,4,8])
def load(split):
    assert os.getenv('SLURM_JOB_ID') and digest(B/'v2.12/release.json')==old.BASE
    p=D/'private_lock.parquet'
    assert digest(p)==read_summary(D/'lock.json')['source']
    f=pd.read_parquet(p,filters=[('split','=',split)],use_threads=False)
    assert f.detection_id.is_unique
    for role,g in f.groupby('role'):
        assert sign(g[['physical_id','detection_id']])==read_summary(D/'lock.json')['roles'][split+'/'+role]['hash'][1]
    old.prod.setup(B)
    old.ker.ND=48
    for k in f.component.unique():grid.prepare_lookup(k)
    old.setup_targets(f)
    return f

def native(g):
    return g[['a0','a1','a2','a3']].to_numpy().reshape(-1,2,2) if 'a0' in g else __import__('deep_pm.coordinate_metric',fromlist=['']).forward_jacobian(g.ra_deg,g.dec_deg,old.prod.CTX[1][g.component.iat[0]][0])
def grouped(v,i):
    z=np.zeros((i.max()+1,)+v.shape[1:])
    np.add.at(z,i,v)
    return z

def partial(g,gaia,mag=False,shuffle=False):
    """Schur complement of common group translations and per-star states, including DR3 prior."""
    model=old.prod.CTX[2];coef=np.array(model['coefficient'])
    if mag:g=g[g.kind.isin(['APO/r']+BANDS)]
    else:g=g[g.kind.isin(BANDS)&g.geom&g.chrom]
    if len(g)<20:return
    g=g.sort_values('sid')
    m=old.prod.CTX[1][g.component.iat[0]]
    P=native(g);inv=np.linalg.inv(P)
    X=design(g,model['terms'])
    Y=g[['jx','jy']].to_numpy()
    if gaia:Y=Y-g[['dxe','dxn']].to_numpy()
    else:Y=Y-g.groupby('sid')[['jx','jy']].transform('mean').to_numpy()
    y=(inv@Y[...,None])[...,0]
    cols=[]
    if mag:
        y+=X[:,:,1:12]@(coef[1:12]*np.isin(np.arange(1,12)%4,[2,3]))
        for band in ['APO/r']+BANDS:
            cols.extend((g.kind.eq(band).to_numpy()[:,None]*g.dm.to_numpy()[:,None]*e for e in np.eye(2)))
    else:
        y+=X[:,:,CORE]@coef[CORE]
        col=g.dc.to_numpy().copy()
        if shuffle:
            rng=np.random.default_rng(220)
            for a in g.groupby('group').indices.values():col[a]=rng.permutation(col[a])
        cols.extend([g.kind.eq(b).to_numpy()[:,None]*col[:,None]*g[['ze','zn']].to_numpy() for b in BANDS])
    n=len(cols)
    for b in (['APO/r'] if mag else [])+BANDS:
        mask=g.kind.eq(b).to_numpy()[:,None]
        for z in [g.dc.to_numpy(),g.fwhm.fillna(0).to_numpy(),(g.ra_deg-g.ra_deg.median()).to_numpy(),(g.dec_deg-g.dec_deg.median()).to_numpy()]+([] if mag else [g.dm.to_numpy()]):
            for e in np.eye(2):cols.append(mask*z[:,None]*e)
    if mag:cols.extend([X[:,:,i] for i in CORE])
    groups,labels=pd.factorize(g.group)
    if len(labels)>500:return
    N=2*len(labels)
    Z=sp.hstack([sp.csr_matrix(np.stack(cols+[y],axis=-1).reshape(len(g)*2,-1)),sp.eye(N,format='csr')[(2*groups[:,None]+np.arange(2)).ravel()]],format='csr')
    v=(2500+g[['sigma_east_mas','sigma_north_mas']].to_numpy()**2).reshape(-1)
    assert np.isfinite(Z.data).all()
    # whitened Gaia state or a free plane line
    a=g[old.GP].to_numpy().reshape(-1,2,5) if gaia else np.concatenate([inv,inv*(years(g.observation_time)-2015.5)[:,None,None]],axis=2)
    p=a.shape[-1]
    i=pd.factorize(g.sid)[0]
    V=sp.csr_matrix((a.ravel(),(np.repeat(np.arange(len(i)*2),p),(np.repeat(i,2)[:,None]*p+np.arange(p)).ravel())),shape=(2*len(g),(i.max()+1)*p))
    W=Z.multiply(1/v[:,None]).tocsr()
    A=grouped(a.transpose(0,2,1)@(a/v.reshape(-1,2,1)),i)
    if gaia:A+=np.eye(p)
    U=V.T@W
    F=(Z.T@W-U.T@kernels.block(np.linalg.pinv(A,hermitian=True))@U).toarray()
    ix=list(range(n))+[len(cols)]
    rest=np.delete(np.arange(len(F)),ix)
    h=F[np.ix_(ix,rest)]
    G=F[np.ix_(ix,ix)]-h@np.linalg.pinv(F[np.ix_(rest,rest)],hermitian=True,rcond=1e-10)@h.T
    return (G+G.T)/2

def train(f):
    out={}
    for mode in ('gaia','blind','repeat','joint','shuffle','mag'):
        rows=[];pop=[]
        for _,g in f.groupby(['origin','component']):
            parts=[]
            for role in (['train','repeat'] if mode=='joint' else ['repeat'] if mode=='repeat' else ['train']):
                t=g[g.role.eq(role)]
                a=partial(t,role=='train' and mode!='blind',mode=='mag',mode=='shuffle')
                if a is not None:parts.append(a);pop.append(t)
            if parts:rows.append(sum(parts))
        if not rows:continue
        v=pd.concat(pop)
        def solve(H):return np.linalg.pinv(H[:-1,:-1],hermitian=True,rcond=1.e-8)@H[:-1,-1]
        H=sum(rows)
        val=solve(H)
        delta=np.array([solve(H-r) for r in rows])
        cov=np.cov(delta.T)*(len(rows)-1)**2/len(rows)
        stats=[]
        for b in (['APO/r'] if mode=='mag' else [])+BANDS:
            g=v[v.kind.eq(b)&v.chrom&v.geom]
            stats.append(dict(b=b,n=g.sid.nunique(),night=g.night.nunique(),v=len(g),groups=g.group.nunique(),
              quantiles=np.percentile(np.c_[g.r,g.obs_gi,g.sec_z,np.arctan2(g.ze,g.zn)],[5,50,95],axis=0) if len(g)>10 else None))
        out[mode]=dict(b=val,cov=cov,support=stats,blocks=len(rows),eig=np.linalg.eigvalsh(H[:-1,:-1]),info=H[:-1,:-1])
    return out

def main():
    action=sys.argv[1]
    if action=='train':
        f=load('dev')
        params=train(f)
        assert set(params)=={'joint','gaia','blind','repeat','shuffle','mag'}
        save_json(D/'train.json',clean(params))
    else:run(action)

if __name__=='__main__':main()
