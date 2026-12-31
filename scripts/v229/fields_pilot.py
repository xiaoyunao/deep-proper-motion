"""P2c pinned aggregate pilot and input contracts. No raw records emitted."""
import os,sys,time,json,resource
from pathlib import Path
from hashlib import sha256
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np,pandas as pd, pyarrow as pa, pyarrow.parquet as pq
from deep_pm.catalogue_v227 import Catalogue,group
from deep_pm.catalogue_v226 import sha

ROOT=Path(os.environ['b'])
HERE=Path(os.environ['v'])/'fields'
OLD=ROOT/'v2.28'
PIN='2ff18ee3bab1cd3da56ba26ff2d546a1869c5ac5bed87e5dc3c867b1ca1ecffa'
PCOLS='physical_id origin component ra dec ra_deg dec_deg E N ve vn en run runs nights r passes spec held reference_used competition pointlike response nfit star obs_gi baseline'.split()
def sha_order(x):return sha256(('229:'+str(x)).encode()).digest()
def partitions(cat):
    assert cat.signature==PIN and len(cat.records)==2266
    return sorted(cat.records,key=sha_order)[:200]
def gaia():
    t=OLD/'gaia/private_gaia.parquet'
    ticket=json.loads(t.with_suffix('.json').read_bytes())
    assert ticket['release']==PIN and sha(t)==ticket['private_hash']
    a=pd.read_parquet(t,use_threads=False)
    assert len(a)==42629 and a.physical_id.is_unique
    return a,ticket
def run():
    assert __debug__ and os.environ.get('SLURM_JOB_ID')
    os.umask(0o077)
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    t=time.monotonic()
    HERE.mkdir(exist_ok=True)
    cat=Catalogue(ROOT/'v2.27/release.json')
    a,m=gaia()
    print('gaia columns',a.columns.tolist(),flush=True)
    for stage in m['inputs']['cache']:
        print(stage,pq.ParquetFile(ROOT/stage/'private_join.parquet').schema_arrow.names,flush=True)
    print('stars',pq.ParquetFile(OLD/'stellar/private_stars.parquet').schema_arrow.names,flush=True)
    sub=a.groupby(['origin','component'],sort=True).indices
    ix=next(q for q in sub.values() if len(q)>=10)
    z=a.iloc[ix]
    assert np.linalg.eigvalsh(group(z,np.ones(len(z))/len(z))['full'])[0]>0
    select=partitions(cat)
    catbytes=lambda names:sum((cat.root/cat.records[k]['path']).stat().st_size for k in names)
    print('planned 200',catbytes(select),sum(cat.records[k]['n'] for k in select),flush=True)
    n=q=h=0
    for f in cat.iter_parts(columns=PCOLS,partitions=select[:2],batch_size=8192):
        n+=len(f);q+=int(f.spec.sum());h+=int(f.held.sum())
        assert np.stack(f.response).shape==(len(f),192)
    print('field pilot',dict(n=n,spec=q,held=h,bytes=catbytes(select[:2]),s=time.monotonic()-t,rssKB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),flush=True)
if __name__=='__main__':run()
