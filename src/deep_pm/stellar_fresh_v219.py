"""Seal private whole-track identities before evaluating the final sample."""
from pathlib import Path
import os
import pandas as pd
import numpy as np
import pyarrow.parquet as pq
from . import stellar_seal_v219 as reg, stellar_fit_v218 as archive
from .io import save_json, read_summary, digest
from .unified_model_v212 import clean

D=reg.D
B=D.parent
labels={'sdss':'early','nsc':'late'}


def opportunities(f):
    sd=f.kind.eq('APO/r')
    a=f.drop_duplicates('sid').set_index('sid')[['origin','component','sample','r','refmag']]
    a['early']=f[sd].groupby('sid').group.first().str.rsplit(':',n=1).str[0]
    a['late']=f[~sd].groupby('sid').night.last()
    t=f.groupby('sid').observation_time
    a['span']=(t.max()-t.min())/365.25
    for key,col,sel in [('run','newrun',sd),('night','newnight',~sd),('exp','newgroup',~sd)]:
        a[key]=f[sel].groupby('sid')[col].all()
    a['indep']=a.run&a.night&a.exp
    a['family']=np.select([a.indep,a.run,a.exp&a.night],['both','early','late'],'identity')
    bins=[(20,21),(21,22),(22,23),(22,22.5),(22.5,23),(23,23.5)]
    out={}
    for label,g in a.groupby('sample'):
        out[label]={}
        for lo,hi in [(0,100)]+bins:
            h=g if lo==0 else g[g.r.ge(lo)&g.r.lt(hi)]
            u=f[f.sid.isin(h.index)]
            e=u.kind.eq('APO/r')
            x={'n':len(h),'novel':h.family.value_counts().to_dict(),'blocks':h.origin.nunique(),
               'components':h.component.value_counts().to_dict(),
               'runs':u.group[e].str.rsplit(':',n=1).str[0].nunique(),
               'nights':u.night[~e].nunique(),'exp':u.group[~e].nunique(),
               'span':h.span.median() if len(h) else None}
            for name,b in [('support',h),('both',h[h.indep])]:
                x[name]={}
                for c in ('origin','early','late'):
                    n=b[c].value_counts().to_numpy()
                    x[name][c]=[len(n),len(b)**2/(n@n) if len(n) else None]
            out[label][f'{lo}-{hi}']=x
    return a,out


def isolate():
    src=reg.OUT/'private_join.parquet'
    sign={'source':digest(src),'protocol':digest(Path('docs/protocol_v219.md')),
          'base':reg.fresh.BASE,'worker':digest(Path(__file__))}
    assert read_summary(D/'intake.json')['sha']==sign['source']
    path=D/'private_frozen.parquet'
    note=D/'isolation.json'
    if note.exists():
        assert read_summary(note)['list']==digest(path)
        return
    # prepare matches v218. Only membership, input quality, dates and photometry are used.
    f,flow=archive.prepare('extra',src,sign)
    f=f[archive.frozen.unseen(f,reg.HISTORY)].copy()
    used=set()
    for root in reg.HISTORY:
        for batch in pq.ParquetFile(root/'private_join.parquet').iter_batches(
                    columns=['detection_id'],batch_size=300000,use_threads=False):
            used.update(batch.column(0).to_pylist())
            if len(used)>1_500_000:
                bad=f.sid[f.detection_id.isin(used)]
                f=f[~f.sid.isin(bad)]
                used.clear()
    f=f[~f.sid.isin(f.sid[f.detection_id.isin(used)])].copy()
    flow['after_old']=len(f.sid.unique())
    for v in (9,10,11,12):
        p=B/f'v2.{v}'/('private_pilot.parquet' if v==9 else 'private_confirm.parquet')
        cols=set(pq.ParquetFile(p).schema_arrow.names)&{'physical_id','detection_id','gid'}
        bad=np.zeros(len(f),bool)
        for col in cols:
            h=pd.read_parquet(p,columns=[col])[col].dropna()
            bad|=f[col].isin(h[h.ne('')]).to_numpy()
        f=f[~f.sid.isin(f.sid[bad])]
        flow['after_v2.'+str(v)]=f.sid.nunique()
    assert f.detection_id.is_unique
    a,out=opportunities(f.sort_values(['sid','observation_time']))
    a.to_parquet(path)
    save_json(note,clean(dict(sign=sign,list=digest(path),flow=flow,counts=out,n=len(a))))
    print('isolated',len(a),flush=True)


def start():
    import multiprocessing as mp
    def intake():
        reg.run()
        reg.fresh.run()
    p=mp.get_context('fork').Process(target=intake)
    p.start()
    p.join()
    assert p.exitcode==0
    isolate()


if __name__=='__main__':start()
