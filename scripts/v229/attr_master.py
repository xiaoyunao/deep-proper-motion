"""Join old physical links back to *all* signed global ownership buckets, including two epochs."""
from attr_freeze import *
import duckdb
from concurrent.futures import ThreadPoolExecutor
ix=b/'v2.23/index'
paths=[ix/('%02d.parquet'%i) for i in range(33)]
def validate(p):
 s=json.loads(p.with_suffix('.json').read_bytes())
 assert p.stat().st_size==s['bytes'] and sha(p)==s['sha']
 return s['n'][0]
if __name__=='__main__':
 out=a/'master.parquet'
 assert not out.exists()
 db=duckdb.connect()
 db.execute("set memory_limit='10GB'; set threads=4; set temp_directory='"+os.environ['TMPDIR']+"';")
 db.read_parquet(str(b/(files['spectra']+'.parquet'))).create_view('spec')
 z=db.sql("select q,external as physical_id from spec where valid and isfinite(pm_e+pm_n)").df()
 assert len(z)==2753187
 print('all links',len(z))
 db.register('targets',z)
 with ThreadPoolExecutor(4) as pool:
  print('verifying buckets',sum(pool.map(validate,paths)))
 db.read_parquet(list(map(str,paths))).create_view('idx')
 db.execute("""copy (select q,physical_id,origin,key_id,status as prior_status,mode as jmode,
         scan_zone,competition as conflict,edge as boundary,sdss_runs as nr,nsc_nights as nn,span_years as years,
         nfit as nvisit,reference_epoch,primary_sample,passes as qc from idx join targets using(physical_id))
         to '"""+str(a/'master-temp.parquet')+"' (format parquet, compression zstd)")
 f=pd.read_parquet(a/'master-temp.parquet')
 assert f.q.is_unique and f.physical_id.is_unique
 print(len(f),f.groupby(['prior_status','jmode','primary_sample']).size().to_dict())
 (a/'master-temp.parquet').replace(out)
