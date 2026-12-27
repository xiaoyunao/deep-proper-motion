import os,time,resource
from .stellar_replay_v219 import *
import pyarrow.parquet as pq
D=B/'v2.20'
assert os.environ['SLURM_JOB_ID'] and digest(B/'v2.12/release.json')==old.BASE
a=time.time()
p=archive.ROOTS['dev']/'private_join.parquet'
assert digest(p)==read_summary(old.O/'intake.json')['sha']
print(pq.ParquetFile(p).schema_arrow.names,flush=True)
f=pd.read_parquet(p,columns=['sample','origin','sid','kind','group','component'])
print(f.groupby('sample').sid.agg(['size','nunique']),flush=True)
names=sorted(f.origin.unique())[:2]
print(f[f.origin.isin(names)].groupby('sample').sid.agg(['size','nunique']),flush=True)
g=pd.read_parquet(p,filters=[('origin','in',names),('sample','in',['test','QSO'])],columns=COLS)
old.prod.setup(B)
print('model',old.prod.CTX[2]['terms'],old.prod.CTX[2]['coefficient'],flush=True)
b=time.time()
n=0
for k,h in g.groupby('component'):
 old.setup_targets(h)
 m=old.prod.CTX[1][k]
 y,t,c,j,d,photo=old.apply(h,m,old.prod.CTX[2])
 for ix in list(h.groupby('sid').indices.values())[:300]:
    old.trial(t[ix],y[ix],c[ix],m[0])
    n+=len(ix)
print(n,time.time()-b)
save_json(D/'pilot.json',dict(n=n,loaded=len(g),setup=b-a,seconds=time.time()-b,peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,sha=digest(p)))
