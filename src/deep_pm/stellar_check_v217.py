"""Post-fit checks only. No estimation of model parameters from evaluation targets."""
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from .stellar_field_v217 import B,D,TAGS,rotation,sky_basis
from .stellar_readout_v216 import primary
from .stellar_metrics_v216 import compact
from .unified_model_v212 import clean
from .io import read_summary,digest,save_json


def match(g,h):
    """Nearest mutual stationary controls, same two endpoint groups. Never use measured PM."""
    ids=[]
    ix=h.groupby(['first','last']).indices
    for name,a in g.groupby(['first','last']).indices.items():
        if name not in ix:continue
        b=ix[name]
        u,v=[sky_basis(z.ra,z.dec)[:,0] for z in (g.iloc[a],h.iloc[b])]
        dist,i=cKDTree(v).query(u)
        _,j=cKDTree(u).query(v)
        keep=(j[i]==np.arange(len(a)))&(dist<=2*np.sin(np.deg2rad(.30)/2))
        ids.extend(zip(a[keep],b[i[keep]]))
    if not ids:return dict(n=0)
    i,j=np.array(ids).T
    assert len(set(i))==len(set(j))==len(i)
    x,y=g.iloc[i],h.iloc[j]
    c,s=rotation(sky_basis(y.ra,y.dec),sky_basis(x.ra,x.dec))
    q=np.array([x[[a+'e',a+'n']].to_numpy() for a in 'JLT']).transpose(1,0,2)
    v=np.array([y[[a+'e',a+'n']].to_numpy() for a in 'JLT']).transpose(1,0,2)
    w=np.stack([c[:,None]*v[:,:,0]-s[:,None]*v[:,:,1],s[:,None]*v[:,:,0]+c[:,None]*v[:,:,1]],axis=2)
    delta=q-w
    change=(q-w)[:,1:]-(q-w)[:,:1]
    out=dict(n=len(i),qso=np.median(q,0),galaxy=np.median(w,0),diff=np.median(delta,0),
             delta_from_j=np.median(change,0),p68=np.percentile(np.linalg.norm(delta,axis=2),68,axis=0))
    rng=np.random.default_rng(216)
    for key in ('origin','early','late'):
        groups=list(x.groupby(key).indices.values())
        out[key]=dict(groups=len(groups))
        if len(groups)<5:continue
        draws=np.array([np.median(np.concatenate([delta[groups[m]] for m in rng.integers(len(groups),size=len(groups))]),0)
                        for _ in range(240)])
        out[key]['ci']=np.percentile(draws,[2.5,97.5],axis=0)
    return out


def allocation(x):
    if len(x)<10:return dict(n=len(x))
    early,late=[np.stack(x[k]) for k in ['Tearly','Tlate']]
    delta=x[['Te','Tn']].to_numpy()-x[['Je','Jn']].to_numpy()
    def summary(y):
        return dict(median=np.median(y,axis=0),radial=np.percentile(np.linalg.norm(y,axis=1),[68,95]))
    return dict(n=len(x),sdss=summary(early),nsc=summary(late),total=summary(delta),
                remainder=summary(delta-early-late))


def run(stage):
    path=D/f'private_{stage}_fit.parquet'
    signature=read_summary(D/f'{stage}_fit.json')
    assert digest(path)==signature['sha']
    t=primary(pd.read_parquet(path))
    t=t[t['sample'].eq('held')|t['mode'].eq('joint_multi_epoch')].copy()
    src={'dev':B/'v2.15/expanded','new':B/'v2.16/new','fresh':D/'fresh'}[stage]/'private_join.parquet'
    assert digest(src)==signature['inputs']['source']
    f=pd.read_parquet(src,columns=['sid','detection_id','kind','group','observation_time','physical_id'],
        filters=[('sample','in',TAGS)],use_threads=False)
    f=f[f.sid.isin(t.sid)].sort_values('observation_time')
    pilot=B/'v2.9/private_pilot.parquet'
    assert digest(pilot)==read_summary(B/'v2.9/pilot.json')['sha']
    tr=pd.read_parquet(pilot,columns=['detection_id','physical_id'],
            filters=[('role','=','train'),('night_test','=',False),('cell_test','=',False)])
    seen=f.detection_id.isin(tr.detection_id)|f.physical_id.isin(tr.physical_id)
    t['pilot']=t.sid.isin(f.sid[seen])
    early=f.kind.eq('APO/r')
    t['first']=t.sid.map(f[early].groupby('sid').group.first())
    t['last']=t.sid.map(f[~early].groupby('sid').group.last())
    assert t[['first','last']].notna().all().all()
    out=dict(sha=signature['sha'],code=digest(Path(__file__)),pilot=t.groupby('sample').pilot.sum().to_dict(),
          references={},matched={},allocation={},source=t.groupby('sample').size().to_dict())
    h=t[t['sample'].eq('held')]
    for lo in (21,22):
        x=t[t['sample'].eq('QSO')&t.r.between(lo,lo+1,inclusive='left')]
        out['matched'][lo]=match(x,h)
        out['allocation'][lo]=allocation(x)
        out['references'][lo]={}
        for name,g in [('good',x[~x.weak]),('sensitive',x[x.weak]),('unseen_exposures',x[x.exp])]:
            out['references'][lo][name]=compact(g,'JLT',['JT','LT'],np.array([[0,2],[1,2]]))
    save_json(D/f'diagnostics_{stage}.json',clean(out))


if __name__=='__main__':
    assert os.environ['SLURM_JOB_ID']
    for stage in ('dev','new','fresh'):run(stage)
