"""Signed post-fit sensitivity. No refit, parameter selection or new catalogue."""
import os
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
import numpy as np
import pandas as pd
import duckdb

from .stellar_check_v217 import match
from .stellar_readout_v216 import primary
from .stellar_metrics_v216 import compact
from .stellar_variance_v216 import TERMS
from .stellar_spatial_v216 import prepare,pairs
from .stellar_field_v217 import B,D,TAGS
from .unified_model_v212 import clean
from .io import read_summary,save_json,digest


def budget(g):
    out={'n':len(g)}
    for m in 'JLT':
        y=g[[m+'e',m+'n']].to_numpy(float)
        v=np.stack(g[m+'cov']).reshape(-1,2,2)
        sigma=np.sqrt(v.diagonal(axis1=1,axis2=2))
        c=np.stack(g[m+'components']).reshape(-1,len(TERMS),3)
        np.testing.assert_allclose(c.sum(1),v[:,[0,0,1],[0,1,1]],atol=1.e-7,rtol=1.e-7)
        common=np.stack(g[m+'draw']).reshape(-1,48,2).var(1,ddof=1)
        def width(z):
            return 1.4826*np.median(abs(z-np.median(z,axis=0)),axis=0)
        out[m]=dict(sigma_med=np.median(sigma,0),unit_nmad=width(y/sigma),
                    common_med=np.median(np.sqrt(common),0),
                    fractions=np.median(c[:,:,[0,2]]/sigma[:,None,:]**2,axis=0),
                    observed_c1=(abs(y)<=sigma).mean(0),
                    centered_c1=(abs(y-np.median(y,0))<=sigma).mean(0))
    return out


def evaluate(stage):
    path=D/f'private_{stage}_fit.parquet'
    rec=read_summary(D/f'{stage}_fit.json')
    assert digest(path)==rec['sha']
    f=primary(pd.read_parquet(path,use_threads=False))
    h=f[f['sample'].eq('held')].copy()
    q=f[f['sample'].eq('QSO')&f['mode'].eq('joint_multi_epoch')].copy()
    star=f[f['sample'].eq('test')&f['mode'].eq('joint_multi_epoch')]
    src={'dev':B/'v2.15/expanded','new':B/'v2.16/new','fresh':D/'fresh'}[stage]/'private_join.parquet'
    assert digest(src)==rec['inputs']['source']
    members=pd.read_parquet(src,columns=['physical_id','detection_id','group','kind','observation_time','sid'],
             filters=[('sample','in',['held','QSO'])],use_threads=False).sort_values('observation_time')
    assert members.detection_id.is_unique
    same=members.physical_id.isin(PILOT.physical_id)
    shared=members.detection_id.isin(PILOT.detection_id)
    overlap=dict(source=h.sid.isin(members.sid[same]).sum(),visit=h.sid.isin(members.sid[shared]).sum())
    touched=members.sid[shared|same]
    assert not q.sid.isin(touched).any()
    h=h[~h.sid.isin(touched)].copy()
    assert len(h)+read_summary(D/f'diagnostics_{stage}.json')['pilot']['held']==(f['sample']=='held').sum()
    early=members.kind.eq('APO/r')
    for frame in (h,q):
        frame['first']=frame.sid.map(members[early].groupby('sid').group.first())
        frame['last']=frame.sid.map(members[~early].groupby('sid').group.last())
    scores=compact(h,'JLT',['JL','JT','LT'],np.array([[0,1],[0,2],[1,2]]),boot=True)
    a=prepare(q[q.r.between(21,23,inclusive='left')].sort_values('sid'),'JLT')
    b=prepare(h.sort_values('sid'),'JLT')
    cross=pairs(a,b,False,217,gindex=1,comparison='L',midpoint=(0,1,2))
    info=dict(source=rec['sha'],pilot=overlap,held=scores,
              qgal={k:cross[k] for k in ('n','raw','errors','centered','probability')},
              components=list(TERMS),matched={},budget=dict(star=budget(star),held=budget(h)))
    for lo in [21,22]:
        t=q[q.r.between(lo,lo+1,inclusive='left')]
        info['budget'][str(lo)]=budget(t)
        info['matched'][str(lo)]=match(t,h)
    print(stage,len(h),overlap,flush=True)
    return clean(info)


def main():
    global PILOT
    assert os.getenv('SLURM_JOB_ID')
    proof=dict(code=digest(Path(__file__)),release=digest(B/'v2.12/release.json'))
    assert proof['release']==read_summary(D/'field.json')['base']
    sources=[]
    for w in (B/'v2.15/expanded',B/'v2.16/new',D/'fresh'):
        df=pd.read_parquet(w/'private_join.parquet',columns=['physical_id','component'],
                           filters=[('sample','=','held')],use_threads=False)
        assert df.physical_id.str.startswith('gal:').all()
        sources.append(df.drop_duplicates())
    full=pd.concat(sources).drop_duplicates()
    active=read_summary(B/'v2.7/main-production/adopted_reference.json')['components']
    with duckdb.connect() as con:
        con.execute('set threads=6')
        for k,g in full.groupby('component'):
            p=B/active[int(k)]['folder']
            ids=pd.DataFrame(dict(tag=g.physical_id.str.slice(4).unique()))
            con.register('h',ids)
            hits=con.execute('SELECT count(*) FROM read_parquet(?) SEMI JOIN h ON cast(reference AS VARCHAR)=tag',
                           [str(p/'private_reference_index.parquet')]).fetchone()[0]
            assert not hits
    proof.update(active_matches=0,checked=len(full))
    pilot=B/'v2.9/private_pilot.parquet'
    assert digest(pilot)==read_summary(B/'v2.9/pilot.json')['sha']
    PILOT=pd.read_parquet(pilot,columns=['physical_id','detection_id'],
              filters=[('role','=','train'),('night_test','=',False),('cell_test','=',False)],use_threads=False)
    stages=['dev','new','fresh']
    with ProcessPoolExecutor(3,mp_context=get_context('fork')) as pool:
        proof['analysis']=dict(zip(stages,pool.map(evaluate,stages)))
    save_json(D/'proof.json',proof)


if __name__=='__main__':main()
