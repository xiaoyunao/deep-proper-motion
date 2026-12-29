"""Read only metadata, identities and costs on a shared node."""
import os,time,resource
import pyarrow.parquet as pq
from pathlib import Path
from .io import digest,read_summary,save_json
from .catalogue_v223 import Catalogue
from .accept_verify_v223 import state

def run(b):
    assert os.environ['SLURM_JOB_ID'] and __debug__
    a=b/'v2.24'
    w=b/'v2.23'
    d=b/'v2.25'
    start=time.monotonic()
    info=read_summary(a/'public/audit.json')
    for r,k in [('v2.12','J'),('v2.23','release')]:
        assert digest(b/r/'release.json')==info[k]==read_summary(Path('results/summary/v225_plan.json'))[k]
    bind=read_summary(w/'private_dependencies.json')
    assert state(b,bind['files'])==bind['stat']
    details={}
    with Catalogue(w/'release.json') as cat:
        assert len(cat.fileset)==33
        for f,m in zip(cat.fileset,cat.meta['partitions']):
            assert f.stat().st_size==m['bytes'] and read_summary(f.with_suffix('.json'))==m
        for k,p in [('ordinary',cat.fileset[0]),('dense',max(cat.fileset,key=lambda p:p.stat().st_size)),
                    ('target',w/'private_cluster_check.parquet'),('revision',cat.fileset[-1])]:
            t=time.monotonic()
            x=pq.ParquetFile(p)
            col=['physical_id','run','night','high_quality']
            q=x.read_row_group(0,columns=col)
            z=x.metadata.row_group(0)
            size=sum(z.column(i).total_compressed_size for i in range(z.num_columns) if z.column(i).path_in_schema in col)
            details[k]=[len(q),size,q.nbytes,time.monotonic()-t]
    sig={}
    for k in ['20','21']:
        p=b/f'v2.{k}/private_lock.parquet'
        sig[k]=digest(p)
        assert sig[k]==read_summary(p.with_name('lock.json'))['source']
    for k in ['index','roles','cluster_visits','control_visits','physical_visits','gaia','qso_predictions']:
        p=a/f'private_{k}.parquet'
        sig[k]=digest(p)
        t=pq.ParquetFile(p)
        print(k,t.metadata.num_rows,' '.join(t.schema_arrow.names))
    print(details)
    save_json(d/'public/preflight.json',dict(samples=details,release=info['release'],J=info['J'],hashes=sig,
             seconds=time.monotonic()-start,kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
if __name__=='__main__':
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
