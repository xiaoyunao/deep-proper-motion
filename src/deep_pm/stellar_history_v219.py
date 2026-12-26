"""Append a more restrictive all-pilot support diagnostic, without accessing PMs."""
from pathlib import Path
import pandas as pd
import pyarrow.parquet as pq
import numpy as np
from .stellar_replay_v219 import B,D,archive
from .stellar_fresh_v219 import opportunities
from .io import digest,save_json,read_summary
from .unified_model_v212 import clean


def run():
    sel=D/'private_frozen.parquet'
    assert digest(sel)==read_summary(D/'isolation.json')['list']
    a=pd.read_parquet(sel)
    f=pd.read_parquet(D/'extra/private_join.parquet',columns=['sid','sample','r','refmag',
            'group','night','kind','observation_time','origin','component'])
    f=f[f.sid.isin(a.index)].copy()
    runs=set();exp=set();night=set()
    info={}
    for i in (9,10,11,12):
        path=B/f'v2.{i}'/('private_pilot.parquet' if i==9 else 'private_confirm.parquet')
        pf=pq.ParquetFile(path)
        if not {'group','night'}.issubset(pf.schema_arrow.names):
            info[i]={'unavailable':True}
            continue
        for batch in pf.iter_batches(columns=['group','night']):
            g=batch.to_pandas().drop_duplicates()
            sd=g.group.str.startswith('SDSS:')
            runs.update(g.group[sd].str.rsplit(':',n=1).str[0])
            exp.update(g.group[~sd])
            night.update(g.night[~sd].dropna())
        info[i]=dict(runs=len(runs),exp=len(exp),night=len(night))
    f['newgroup']=~f.group.isin(exp)
    f['newrun']=~f.group.str.rsplit(':',n=1).str[0].isin(runs)
    f['newnight']=~f.night.isin(night)
    for field,orig in [('newrun','run'),('newgroup','exp'),('newnight','night')]:
        f[field]&=f.sid.map(a[orig]).fillna(False)
    h,out=opportunities(f.sort_values(['sid','observation_time']))
    path=D/'private_history.parquet'
    h.to_parquet(path)
    # Reproduce the v218 extra totals by the same original historical definition.
    src=archive.ROOTS['extra']/'private_join.parquet'
    sign={'source':digest(src)}
    assert sign['source']==read_summary(archive.D/'audit_extra.json')['sign']['source']
    g=pd.read_parquet(src,columns=['sid','sample','r','refmag','group','night','kind','observation_time',
                                  'origin','component','gid','physical_id'])
    ix=pd.read_parquet(archive.D/'private_extra_pm.parquet',columns=['sid'],filters=[('task','=','pm')])
    g=g[g.sid.isin(ix.sid)].copy()
    prior=archive.frozen.unseen(g,(*archive.frozen.HISTORY,archive.frozen.D/'fresh'))
    assert prior.all()
    old,stats=opportunities(g)
    save_json(D/'history.json',clean(dict(pilots=info,extended=out,extra=stats,sign=sign,
                 sha=digest(path),code=digest(Path(__file__)))))
