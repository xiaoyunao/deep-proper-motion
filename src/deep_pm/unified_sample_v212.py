"""Prospective QSO confirmation, independent origins, no outcome-driven selection."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from hashlib import sha256
import os
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import duckdb
from . import chromatic_visits_v29 as intake
from .chromatic_pilot_v29 import load_visits
from .production_targets_v27 import context
from .io import digest,save_json,read_summary

BASE='3db197b42e1b03d832788e05073b26bbedacbf38c49abbb51f16006d5f411779'

def selected(entries,prior):
    avail=sorted((e for e in entries if e['core'] not in prior),
                 key=lambda e:sha256(('v212:'+e['core']).encode()).digest())
    return avail[:960]

def run(b):
    w=b/'v2.12'
    last=b/'v2.11'
    assert digest(last/'release.json')=='260481e9ed648ca3636ac8a3a963deef90e4b1c5b438708e05bfa5c8b5152857'
    prev=b/'v2.10'
    old=b/'v2.9'
    assert digest(prev/'release.json')=='14d940938f81b888717b01169e55dcce7c27d3e7ebf2cd12bb314c538ff1e094'
    assert digest(old/'release.json')==BASE
    stage=old/'adopted/v2.8/adoption'
    for path in (stage/'science').glob('private*.parquet'):
        print(path.name,pq.ParquetFile(path).schema_arrow.names,flush=True)
    for k in range(4):
        f=prev/f'private_response_{k}.npz'
        assert digest(f)==read_summary(prev/f'response_{k}.json')['sha']
        with np.load(f) as x:print(k,{t:x[t].shape for t in x},flush=True)
    with duckdb.connect(str(stage/'amendments.duckdb'),read_only=True) as db:
        print('amendment columns',db.sql('select * from additions limit 0').columns,flush=True)
    groups,models,version,_=context(b)
    assert version==read_summary(old/'inventory.json')['reference']
    registry=b/'v2.4/joint/registration/private_full_coordinate_plan.json'
    entries=read_summary(registry)['cores']
    origins=selected(entries,set(read_summary(last/'private_visit_design.json')['origins']) | set(read_summary(old/'private_visit_design.json')['origins']) | set(read_summary(prev/'private_visit_design.json')['origins']))
    p=old/'private_pilot.parquet'
    assert digest(p)==read_summary(old/'pilot.json')['sha']
    used=pd.read_parquet(p,columns=['physical_id']).physical_id.unique()
    other=prev/'private_confirm.parquet'
    assert digest(other)==read_summary(prev/'confirmation.json')['sha']
    used=np.union1d(used,pd.read_parquet(other,columns=['physical_id']).physical_id.unique())
    p=last/'private_confirm.parquet'
    assert digest(p)==read_summary(last/'confirmation.json')['sha']
    used=np.union1d(used,pd.read_parquet(p,columns=['physical_id']).physical_id.unique())
    spectra=stage/'science/private_spectra.parquet'
    f=pd.read_parquet(spectra,columns=['external','q','reference_r','valid'])
    f=f[f.valid].drop(columns='valid')
    f=f[~f.external.isin(used)].dropna(subset=['external']).drop_duplicates('external')
    f=f.rename(columns={'external':'physical_id','reference_r':'refmag'}).set_index('physical_id')
    f['sample']='QSO'
    signature=sha256(''.join([BASE,version,digest(spectra),digest(registry),digest(Path(intake.__file__)),
                   digest(Path('docs/protocol_v212.md'))]).encode()).hexdigest()
    (w/'visits').mkdir(exist_ok=True)
    save_json(w/'private_visit_design.json',dict(sha=signature,origins=[e['core'] for e in origins]))
    intake.COMMON=b,f,groups,models,signature,w/'visits',True
    with ProcessPoolExecutor(max_workers=55) as pool:
        for k,x in enumerate(pool.map(intake.one,origins)):
            if k%50==0:print('complete',k,flush=True)
    a=load_visits(w,models)
    with duckdb.connect(str(stage/'amendments.duckdb'),read_only=True) as db:
        ids=db.sql('select previous_id from aliases').fetchnumpy()['previous_id']
    a=a[~a.physical_id.isin(ids)].copy()
    assert not a.physical_id.isin(used).any()
    a['role']='fresh'
    path=w/'private_confirm.parquet'
    a.to_parquet(path,index=False,compression='zstd')
    save_json(w/'confirmation.json',dict(release=BASE,reference=version,input=signature,
        visits=len(a),sources=a.physical_id.nunique(),origins=len(origins),sha=digest(path)))

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
