"""Metadata-only scan, bounded reads and role inputs. No external residuals."""
import os,time,resource,json
from pathlib import Path
import pyarrow.parquet as pq
from .io import digest,read_summary
from .catalogue_v223 import Catalogue
from .physics_v224 import metadata

def run(b,d):
    start=time.monotonic()
    w=b/'v2.23'
    labels=read_summary(Path('results/summary/v224_plan.json'))
    assert digest(w/'release.json')==labels['release'] and digest(b/'v2.12/release.json')==labels['J']
    info=dict(inputs={},samples=[])
    for name in ['private_quality_frozen.parquet','private_dependencies.json','private_cluster_check.parquet',
                 'private_cluster_response.npy','private_external_j.parquet','index/32.parquet','private_examples.parquet']:
        p=w/name
        info['inputs'][name]=digest(p)
        if p.suffix=='.parquet':print(name,pq.ParquetFile(p).schema_arrow.names)
    assert info['inputs']['private_quality_frozen.parquet']==read_summary(w/'quality_join.json')['sha']
    with Catalogue(w/'release.json') as c:
        assert len(c.fileset)==33
        for f,ref in zip(c.fileset,c.meta['partitions']):
            assert f.stat().st_size==ref['bytes'] and read_summary(f.with_suffix('.json'))['sha']==ref['sha']
        for label,p in [('ordinary',c.fileset[0]),('dense',max(c.fileset,key=lambda f:f.stat().st_size)),
                        ('target',w/'private_cluster_check.parquet'),('revision',c.fileset[-1])]:
            before=time.monotonic()
            x=pq.ParquetFile(p)
            fields=['physical_id','high_quality','run','night']
            r=x.read_row_group(0,columns=fields)
            assert r.num_rows>0 and r.num_columns==4
            a=x.metadata.row_group(0)
            size=sum(a.column(k).total_compressed_size for k in range(a.num_columns) if a.column(k).path_in_schema in fields)
            info['samples'].append([label,len(r),size,r.nbytes,time.monotonic()-before])
        for k,v in info['inputs'].items():
            if 'v2.23/'+k in c.files:assert c.files['v2.23/'+k]==v
        print(info['samples'])
    for p in [b/'v2.20/private_lock.parquet',b/'v2.16/new/private_cluster.parquet',b/'v2.11/private_HLC.parquet']:
        print(p.name,pq.ParquetFile(p).schema_arrow.names)
    info['seconds']=time.monotonic()-start
    info['peak_kib']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    info['tmp']=sum(f.stat().st_size for f in Path(os.environ['TMPDIR']).rglob('*') if f.is_file())
    path=d/'public/preflight.json'
    if not path.exists():path.write_text(json.dumps(info))
    metadata(b,d)
    print('PREFLIGHT_OK',info['seconds'])

if __name__=='__main__':
    assert __debug__ and os.environ['SLURM_JOB_ID']
    b=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    run(b,b/'v2.24')
