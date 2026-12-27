
"""Development-only proxy r for held galaxies lacking project magnitude.

The archive labels these rows by the reference ID. The proxy does not
redefine astrometric eligibility, the signed response, or catalogue IDs.
"""
import os
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.spatial import cKDTree
from deep_pm.io import digest,save_json
from deep_pm.unified_model_v212 import clean
from deep_pm.physics_v224 import xyz, write_private, relative, bands


def matches(d,sources):
    ids=[]
    target=xyz(sources.ra0,sources.dec0)
    tree=cKDTree(target)
    radius=2*np.sin(np.deg2rad(.25/3600))
    for batch in pq.ParquetFile(d/'private_roles.parquet').iter_batches(batch_size=250000,
          columns=['physical_id','ra_deg','dec_deg','held','role','reserve']):
        a=batch.to_pandas()
        a=a[a.held&a.role.eq('dev')&~a.reserve].copy()
        if not len(a):continue
        v=xyz(a.ra_deg,a.dec_deg)
        close=tree.query(v,k=2,distance_upper_bound=radius)[0]
        ids.append(a[np.isfinite(close[:,0])].assign(unique=~np.isfinite(close[np.isfinite(close[:,0]),1])))
    base=pd.concat(ids,ignore_index=True)
    sky=cKDTree(xyz(base.ra_deg,base.dec_deg))
    dist,index=sky.query(target,k=2,distance_upper_bound=radius)
    both=np.isfinite(dist[:,0])&~np.isfinite(dist[:,1])
    modest=base.iloc[index[both,0]][['physical_id','unique']].copy()
    modest['sid']=sources.sid.to_numpy()[both]
    modest=modest[modest.unique].drop(columns='unique')
    assert modest.physical_id.is_unique and modest.sid.is_unique
    ids=set(modest.physical_id)
    blocks=[]
    for b in pq.ParquetFile(d/'private_index.parquet').iter_batches(batch_size=262144,columns=['physical_id','r','held']):
        ref=b.to_pandas()
        blocks.append(ref[ref.physical_id.isin(ids)])
    ref=pd.concat(blocks,ignore_index=True)
    a=modest.merge(ref,on='physical_id',validate='one_to_one')
    assert len(a)==len(modest) and a.held.all()
    return a,dict(raw=len(sources),near=int(np.isfinite(dist[:,0]).sum()),unique=len(a),valid=int(a.r.notna().sum()))


def run(d):
    assert __debug__ and os.environ['SLURM_JOB_ID']
    z=pd.read_parquet(d/'private_physical_sources.parquet')
    h=z[z.role.eq('held')&z.r.isna()].copy()
    if not len(h):return
    prox,summary=matches(d,h)
    prox=prox[np.isfinite(prox.r)]
    if not len(prox):return save_json(d/'public/physics_auxiliary.json',clean(dict(support=summary)))
    write_private(prox,d/'private_physics_proxyr.parquet')
    v=pd.read_parquet(d/'private_physical_visits.parquet')
    proxy=v.sid.isin(prox.sid)
    assert v.loc[proxy,'r'].isna().all()
    # In-memory auxiliary diagnostics only. Magnitude uncertainty unavailable:
    # remove this nuisance column in all three roles of this auxiliary contrast.
    t=v[~v.role.eq('held') | proxy].copy()
    t['r']=t.r.fillna(t.sid.map(prox.set_index('sid').r))
    t['magok']=t.magok|t.sid.isin(prox.sid)
    t['magnitude_error_median']=0.
    print('mutual only',summary,flush=True)
    stats=bands(t)
    res=relative(t[t.role.eq('held')])
    src={q:digest(d/f'private_{q}.parquet') for q in ['physical_sources','physical_visits','physics_proxyr','roles','index']}
    save_json(d/'public/physics_auxiliary.json',clean(dict(support=summary,proxy_bands=stats,relative=res,
        sources=src,code=digest(Path(__file__)))))

if __name__=='__main__':
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion/v2.24')
