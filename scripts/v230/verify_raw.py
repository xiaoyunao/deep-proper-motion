"""Independent read of the unclassified external catalogue and clipped-bin counts."""
import os,json
from pathlib import Path
import numpy as np
import pandas as pd
import duckdb
from test_v228_pairs import sha
assert __debug__ and os.environ['SLURM_JOB_ID']
b=Path(os.environ['b']);v=Path(os.environ['v'])
out=v/'public/yield'
p=b/'v2.29/attr/base.parquet'
assert sha(p)==json.loads((out/'inputs.json').read_text())['base']
db=duckdb.connect()
db.execute('set threads=2')
db.execute("set memory_limit='1800MB'")
db.read_parquet(str(p)).create_view('old')
sql="""with f as (select floor(reference_r)::int as band,tile, q, xiao_pm_e as xe,xiao_pm_n as xn,E,N
from old where (wherebits & 11)=11 and reference_r>=21 and reference_r<23.5),
tt as (select *,coalesce(isfinite(xe) and isfinite(xn),false) as ax,
coalesce(isfinite(E) and isfinite(N),false) as at0 from f)
select band,tile,count(*) as n,count(distinct q) as nq,
sum(ax::int) as X,sum(at0::int) as T,
sum((ax and xe*xe+xn*xn<=400)::int) as xok,sum((at0 and E*E+N*N<=400)::int) as tok,
sum((ax and at0 and xe*xe+xn*xn>400 and E*E+N*N<=400)::int) as plus,
sum((ax and at0 and xe*xe+xn*xn<=400 and E*E+N*N>400)::int) as minus
from tt group by band,tile"""
x=db.execute(sql).df()
assert x.n.eq(x.nq).all() and x.n.sum()==1861221
x[['band','tile']]=x[['band','tile']].astype('int64')
x['outer']=x.tile.where(~x.tile.isin(x.loc[x.n<30,'tile']),-1)
compare='n X T xok tok plus minus'.split()
f=pd.read_csv(out/'tile.csv.gz')
idx=['band','outer']
pd.testing.assert_frame_equal(x.groupby(idx)[compare].sum(),f.groupby(idx)[compare].sum(),check_dtype=False)
print('direct',x.n.sum(),len(x))
# Direct independent cross-check on the X records selected from the frozen v2.30 sample.
q=pd.read_parquet(v/'trace/target.parquet')
g=q[q.series=='v230']
db.register('targets',g[['q','region']])
r=db.execute("""select region,band,count(*) as n,sum(case when X then 1 else 0 end) as accepted
 from old inner join targets using(q) group by region,band""").df().astype({"band":"int64"}).set_index(['region','band']).sort_index()
x2=pd.read_csv(out/'x_sample.csv').set_index(['region','band']).sort_index()
pd.testing.assert_frame_equal(x2[['n','accepted']],r,check_dtype=False)
(out/'direct.json').write_text(json.dumps(dict(raw_rows=int(x.n.sum()),raw_band_tiles=len(x),x_sparse=int(r.n.sum()),DESI=int(r.accepted.sum()),columns=compare)))
print('X cross check',int(r.accepted.sum()))
