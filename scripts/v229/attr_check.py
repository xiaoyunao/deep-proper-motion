"""Independent SQL join and key expansion directly from the frozen inputs."""
from attr_freeze import *
import duckdb
from check_v229 import accounting
import gzip
if __name__=='__main__':
 db=duckdb.connect();db.execute("set threads=3; set memory_limit='9GB'")
 for k in files:
  db.read_parquet(str(b/(files[k]+'.parquet'))).create_view('t'+k)
 # Explicit single-thread ordered scan, separate numbering after the nominal cut.
 db.execute("set threads=1")
 db.execute("create temp table o as select row_number() over ()-1 as id,q as orig,origin,ra,dec,reference_r as r,xiao_pm_e as e,xiao_pm_n as n from told")
 db.execute("create temp table m as select row_number() over ()-1+1756353 as id,TARGETID as orig from tnominal where not prior_nominal_neighbor")
 db.execute("set threads=3")
 data=db.sql("""with parent as (select id,cast(orig as varchar) as orig, origin,ra,dec,r,e,n from o union all
 select q,cast(m.orig as varchar),'increment',ra,dec,reference_r,xiao_pm_e,xiao_pm_n from textra join m on id=q),
 direct as (select q from tspectra s inner join tcurrent t on t.physical_id=s.external where s.valid and isfinite(s.pm_e+s.pm_n))
 select id,orig,origin,ra,dec,r,isfinite(e+n) as hasx, q is not null as hast from parent left join direct on id=q where r>=21 and r<23.5""").df()
 mask=np.load(u/'area/private_opportunity.npy',allow_pickle=False).reshape(180,360,20,20).transpose(0,2,1,3).reshape(3600,7200)
 d=data[(mask[np.minimum(3599,((data.dec+90)*20).astype(int)),(data.ra%360*20).astype(int)]&11)==11].fillna({'hasx':False}).copy()
 x=d[(d.r>=22)&(d.r<23)&d.hasx&~d.hast]
 salt=(a/'salt').read_bytes()
 keys={hashlib.sha256(salt+f"{r.origin}:{r.orig}:{r.id}".encode()).hexdigest() for r in x.itertuples()}
 assert len(x)==len(keys)==132885 and keys==set(pd.read_csv(a/'frozen.csv.gz').key_sha256)
 print('SQL verified',len(keys),d.groupby([np.floor(d.r),d.hasx,d.hast]).size().to_dict())
 if (a/'classified.csv.gz').exists():
  print(accounting(a/'frozen.csv.gz',a/'classified.csv.gz'))
  f=pd.read_parquet(a/'classified.parquet')
  assert set(f.q)==set(d.id) and len(f)==len(d)
  q=f[f.quad.eq('onlyX')&f.band.eq(22)]
  assert set(q.q)==set(x.id)
  assert not f.loc[f.patch,'T'].any() and not f.loc[f.patch,'matched_id'].duplicated().any()
  assert not f.loc[f.patch,'matched_id'].isin(pd.read_parquet(a/'signed.parquet').physical_id).any()
  z=pd.read_csv(pub/'01_attrition_flow.csv')
  for row in z.itertuples():
   t=f[(f.band==row.band)&(f.quad==row.quad)&(f.first_reason==row.first_reason)]
   assert row.n==len(t) and t.patch.sum()==row.patch
  print('all lineages closed')
