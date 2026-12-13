"""Power and sampling for physical disjointness. No coefficient changes or new sources."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import os
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from .final_model_v211 import KINDS,CORE,colour
from .unified_model_v212 import clean,support
from .chromatic_pilot_v29 import strata
from .chromatic_endpoints_v29 import field
from .closure_pilot_v210 import score
from .io import read_summary,digest,save_json

def bounds(f,label):
    f=f.reset_index(drop=True)
    # .indices indexes the filtered table. Use original positions for cluster reweighting.
    cells=[g.index.values for _,g in strata(f).groupby('stratum')]
    a=f[['basee','basen']].to_numpy()
    b=f[[label+'e',label+'n']].to_numpy()
    out=dict(n=len(f),unique=f.physical_id.nunique(),cells=len(cells),eligible=sum(map(len,cells)),
             field=[score(f,k) for k in ('base',label)],direct=int(f.direct.sum()),
             summary=f[['obs_gi','refmag','air','span','visits']].median().to_dict(),
             instrument=f.primary_instrument.value_counts().to_dict())
    for k in ['run','night','cell']:
        code,levels=pd.factorize(f[k].fillna('none'))
        rng=np.random.default_rng(212)
        changes=[]
        for i in range(499):
            w=rng.exponential(size=len(levels))[code]
            z=[np.average(np.linalg.norm(y,axis=1),weights=w) for y in [a,b]]
            changes.append([z[1]-z[0],field(b,w,cells)[0]-field(a,w,cells)[0] if cells else 0])
        out[k]=dict(units=len(levels),mean_radial=np.percentile(np.array(changes)[:,0],[2.5,50,97.5]),
              field=np.percentile(np.array(changes)[:,1],[2.5,50,97.5]) if cells else None)
    return out

def audit(label):
    b,t=DATA
    w=b/('v2.11' if label=='core' else 'v2.12')
    assert digest(w/'private_result.parquet')==read_summary(w/'paired.json')['sha']
    f=pd.read_parquet(w/'private_result.parquet')
    f=f[f.zone.eq(3)&f.refmag.between(21,23.5,inclusive='left')]
    if label=='trial':f=f[f['mode'].str.startswith('joint')]
    assert digest(w/'private_confirm.parquet')==read_summary(w/'confirmation.json')['sha']
    a=colour(pd.read_parquet(w/'private_confirm.parquet'))
    counts=[]
    if label=='trial':
        a=support(a)
        for (band,role),u in a.groupby(['kind','pointlike']):
            flag=band in CORE
            counts.append(dict(band=band,point=role,sources=u.physical_id.nunique(),visits=len(u),
              nights=u.night.nunique(),groups=u.group.nunique(),
              k=(u.chrom & u.geom & flag).sum(),l=(u.chrom & role & flag).sum(),m=(u.magok & role & flag).sum(),
              k_no_r=(u.chrom & u.geom & flag & u.r.isna()).sum(),m_no_colour=(~u.chrom & role & flag & u.magok).sum()))
        a['supported']=a.chrom&a.geom
    a=a[a.physical_id.isin(f.physical_id)]
    hits=a[a.kind.isin(CORE)&a.supported]
    f['direct']=f.physical_id.isin(hits.physical_id)
    f['air']=f.physical_id.map(a[a.survey.eq('NSC')].groupby('physical_id').sec_z.median())
    f['lv']=np.log1p(f.visits)
    rows={'application':counts}
    for k in ['night','group','cell','physical_id']:
        m=a[k].isin(t[k]) | a[k].isna()
        f['seen_'+k]=f.physical_id.isin(a.loc[m,'physical_id'])
        rows[k]=dict(seen=f['seen_'+k].sum(),unseen=(~f['seen_'+k]).sum(),shared=a.loc[m,k].nunique())
    unseen=f[~f.seen_night]
    if label=='core':assert len(unseen)==2184
    rows['no_night']=bounds(unseen,label)
    rows['no_group_or_night']=bounds(f[~f.seen_night&~f.seen_group],label)
    f=f.dropna(subset=['obs_gi','air','primary_instrument'])
    fields=['obs_gi','refmag','air','span','lv']
    pairs=[]
    for (k,j),v in f.groupby(['primary_instrument','direct']):
        u=v[~v.seen_night];c=v[v.seen_night]
        if not len(u) or not len(c):continue
        scale=np.array([.3,.3,.15,2.,.6])
        d,i=cKDTree(c[fields].to_numpy()/scale).query(u[fields].to_numpy()/scale)
        good=d<=1.5
        pairs.append((u[good],c.iloc[i[good]]))
    if pairs:
        rows['matched']=[bounds(pd.concat([v[i] for v in pairs]),label) for i in [0,1]]
    print(label,rows['night'],rows['no_night']['direct'],flush=True)
    return rows

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    b=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    p=b/'v2.9/private_pilot.parquet'
    assert digest(p)==read_summary(b/'v2.9/pilot.json')['sha']
    t=colour(pd.read_parquet(p,filters=[('role','=','train'),('night_test','=',False),('cell_test','=',False)]))
    DATA=b,t.loc[t.supported&t.kind.isin(KINDS),['physical_id','night','group','cell']]
    with ProcessPoolExecutor(2) as pool:
        result=dict(zip(['prior','fresh'],pool.map(audit,['core','trial'])))
    from .production_targets_v27 import context
    _,models,version,_=context(b)
    prod=b/'v2.12/production'
    ref=read_summary(prod/'reference.json')
    assert ref['parent']==version
    by_group=[]
    for k,m in enumerate(models):
        folder=prod/f'reference/component-{k:04d}'
        assert digest(folder/'adopted.npz')==ref['components'][k]['sha']
        with np.load(folder/'adopted.npz') as z:
            group=np.load(folder/'groups.npy',mmap_mode='r')
            freq=np.bincount(group,minlength=len(m[1]))
            delta=z['position']-m[2]
            old=np.load(b/f'v2.11/private_response_{k}.npz')['shift']
            q=np.linalg.norm(delta-old,axis=1)
            for name,mask in [('NSC',m[1].str.startswith('NSC:')),('SDSS',~m[1].str.startswith('NSC:'))]:
                if not mask.any():continue
                idx=np.flatnonzero(mask)[q[mask].argmax()]
                by_group.append(dict(component=k,survey=name,groups=mask.sum(),max_support=freq[idx],
                    above5mas=(q[mask]>5).sum(),actual=np.percentile(np.linalg.norm(delta[mask],axis=1),[50,95,99,100]),
                    nonlinear=np.percentile(q[mask],[50,95,99,100])))
    result['frame']=by_group
    save_json(b/'v2.12/overlap.json',clean(result))
