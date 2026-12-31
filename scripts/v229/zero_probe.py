"""Private pilot: no PM selection. Headers, role counts and projected visit cost."""
from pathlib import Path
import os, json, time, resource
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
def main():
    assert __debug__ and os.environ.get('SLURM_JOB_ID')
    start=time.monotonic()
    b=Path(os.environ['b']);out=Path(os.environ['v'])/'zero';out.mkdir(mode=0o700,exist_ok=True)
    base=b/'v2.28';old=b/'v2.27'
    info={}
    for key,p in [('gaia','gaia/private_gaia.parquet'),('stars','stellar/private_stars.parquet'),('spec','census/qso.parquet')]:
        f=base/p; h=pq.ParquetFile(f)
        info[key]=dict(n=h.metadata.num_rows,bytes=f.stat().st_size,cols=h.schema_arrow.names)
        if key!='spec': print(key,h.metadata.num_rows,','.join(h.schema_arrow.names))
    names='physical_id partition fresh_point role spec pointlike r runs status nights star passes clean_spec seen25 seen26 obs_gi'.split()
    q=pd.read_parquet(base/'census/qso.parquet',columns=names)
    assert len(q)==2325668 and q.physical_id.is_unique and q.fresh_point.sum()==195889
    t=q[q.fresh_point & (q.r>=22)&(q.r<23)]
    flow=[int(((t.passes&mask)==mask).sum()) for mask in [0,3,7,127]]
    print('flow',flow); assert flow==[25595,22244,6412,4603]
    parts=json.loads((old/'release.json').read_text())['parts']
    assert set(q.partition).issubset(parts)
    keep=q.fresh_point|(q.pointlike & q.clean_spec & q.role.eq('control') & ~q.seen25 & ~q.seen26)
    a=q[keep].assign(bright=q.r.lt(21),faint=q.r.ge(22)&q.r.lt(23),red=q.obs_gi.ge(1.5),m=q.runs.gt(1))
    g=a.groupby('partition')['bright faint red m'.split()].sum()
    g['nvis']=[parts[k]['visits'] for k in g.index]
    g['total']=a.groupby('partition').size()
    g.to_csv(out/'partition.csv')
    k=g.loc[g.nvis<=g.nvis.median()].bright.idxmax()
    p=(old/parts[k]['path']).parent/'visits.parquet'
    pf=pq.ParquetFile(p)
    f=pf.read_row_group(0,columns=['physical_id','kind','ze','zn','survey']).to_pandas()
    print('visits',k,p.stat().st_size,','.join(pf.schema_arrow.names))
    print('pilot rows',len(f),'kinds',f.kind.value_counts().to_dict(),'finite projections',int((np.isfinite(f.ze)&np.isfinite(f.zn)).sum()))
    print('partitions',len(g),g[['bright','faint','red','m','nvis','total']].quantile([0,.5,.95,1]).to_dict())
    print('elapsed,RSS',time.monotonic()-start,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
if __name__=='__main__': main()
