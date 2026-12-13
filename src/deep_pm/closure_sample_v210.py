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
                 key=lambda e:sha256(('v210:'+e['core']).encode()).digest())
    target=[e for e in avail[768:] if 0<=np.mean(e['spec']['ra'])<30 and 30<=np.mean(e['spec']['dec'])<50]
    return avail[:768]+target[:64]

def run(b):
    w=b/'v2.10'
    old=b/'v2.9'
    assert digest(old/'release.json')==BASE
    prod=b/'v2.7/main-production'
    stage=old/'adopted/v2.8/adoption'
    for path in [stage/'science/private_spectra.parquet',stage/'science/private_HLC.parquet',
                 next((b/'v2.6/visits').glob('*.parquet')),next((prod/'origins').glob('*.parquet'))]:
        print(path.name,pq.ParquetFile(path).schema_arrow.names,flush=True)
    with duckdb.connect(str(prod/'graph/reference.duckdb'),read_only=True) as db:
        print(db.sql('describe active').fetchall(),flush=True)
    groups,models,version,_=context(b)
    assert version==read_summary(old/'inventory.json')['reference']
    registry=b/'v2.4/joint/registration/private_full_coordinate_plan.json'
    entries=read_summary(registry)['cores']
    origins=selected(entries,set(read_summary(old/'private_visit_design.json')['origins']))
    p=old/'private_pilot.parquet'
    assert digest(p)==read_summary(old/'pilot.json')['sha']
    used=pd.read_parquet(p,columns=['physical_id']).physical_id.unique()
    spectra=stage/'science/private_spectra.parquet'
    f=pd.read_parquet(spectra,columns=['external','q','reference_r'])
    f=f[~f.external.isin(used)].dropna(subset=['external']).drop_duplicates('external')
    f=f.rename(columns={'external':'physical_id','reference_r':'refmag'}).set_index('physical_id')
    f['sample']='QSO'
    signature=sha256(''.join([BASE,version,digest(spectra),digest(registry),digest(Path(intake.__file__)),
                   digest(Path('docs/chromatic_protocol_v210.md'))]).encode()).hexdigest()
    (w/'visits').mkdir(exist_ok=True)
    save_json(w/'private_visit_design.json',dict(sha=signature,origins=[e['core'] for e in origins]))
    intake.COMMON=b,f,groups,models,signature,w/'visits'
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
