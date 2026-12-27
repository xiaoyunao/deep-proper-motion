import os,json,time,resource,hashlib
from pathlib import Path
import duckdb,pyarrow.parquet as pq
from .io import digest,read_summary
from . import release_p0_v219 as old
from .unified_release_v212 import open_master
B=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
D=B/'v2.23'
W=B/'v2.12/production'
def run():
    t=time.monotonic()
    assert os.getenv('SLURM_JOB_ID')
    assert digest(W.parent/'release.json')==old.RELEASE
    assert digest(W/'reference.json')=='2bd92533f55a85ee5be5836ece0f193464c479a3b4df8f7d33f40f69e990a6b8'
    own=read_summary(W/'private_owners.json');files=read_summary(W/'private_state_manifest.json')['files']
    reg={e['core']:e['spec'] for e in read_summary(B/'v2.4/joint/registration/private_full_coordinate_plan.json')['cores']}
    cand=sorted([n for n,z in own['origins'].items() if 15000<=z[0]<=55000 and z[2]<1.5e9 and n+'.parquet' in files],key=lambda n:hashlib.sha256(('219:'+n).encode()).hexdigest())[:6]
    dense=max((n for n in own['origins'] if n+'.parquet' in files and own['origins'][n][0]<125000 and own['origins'][n][2]<2.0e9),key=lambda n:own['origins'][n][0])
    print('duckdb',duckdb.__version__)
    p=cand[0]+'.parquet'
    for x in [B/'v2.7/main-production/origins'/p,W/'owners'/p,W/'delta'/p,B/'v2.10/scope/0.parquet',W/'private_motion.parquet']:
        f=pq.ParquetFile(x)
        print(x.parent.name,f.metadata.num_rows,','.join(f.schema_arrow.names))
    out={'probes':[]}
    for n in ['motion',dense]+cand:
        print('probe',n,own['origins'].get(n,[None])[0])
        a=time.monotonic()
        q,_,_=old.inspect(B,n,own,files,reg)
        f=W/'delta'/(n+'.parquet')
        q.update(seconds=time.monotonic()-a,compressed=f.stat().st_size,decoded=sum(pq.read_metadata(f).row_group(i).total_byte_size for i in range(pq.read_metadata(f).num_row_groups)))
        print(n,q['seconds'])
        out['probes'].append(q)
        (D/'receipts/probes.json').write_text(json.dumps(out,default=int))
    with open_master(B) as db:
        db.execute("set threads=8; set memory_limit='26GB';set max_temp_directory_size='45GiB'")
        db.execute('set temp_directory=?',[os.environ['TMPDIR']])
        print('master',db.table('master').columns)
        (D/'private_views.json').write_text(json.dumps(db.sql("select database_name,view_name,sql from duckdb_views() where not internal").fetchall()))
        print('db',db.sql("select database_name,table_name,estimated_size from duckdb_tables() where not internal").fetchall()[:18])
        for v in ['parent_cat.master','changed.additions','changed.aliases']:
            print(v,db.table(v).columns)
    out.update(elapsed=time.monotonic()-t,rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    (D/'receipts/pilot.json').write_text(json.dumps(out,default=int))
if __name__=='__main__':run()
