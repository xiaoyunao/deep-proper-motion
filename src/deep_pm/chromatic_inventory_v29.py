"""Inventory signed, frozen inputs and actual support without reading evaluation motions."""
import os
from pathlib import Path
from collections import Counter
import pandas as pd
import pyarrow.parquet as pq
from .io import digest, read_summary, save_json
from .production_targets_v27 import context

def run(b):
    out=b/'v2.9'
    w=b/'v2.8/adoption'
    release=read_summary(w/'release.json')
    assert release['master_rows']==902927408 and digest(w/'amendments.duckdb')==release['amendment_database']
    groups,models,sha,_=context(b)
    plan=b/'v2.4/joint/registration/private_full_coordinate_plan.json'
    entries=read_summary(plan)['cores']
    src=b/'v2.7/paired/visits.parquet'
    paths=[src,*sorted((w/'science').glob('private_*.parquet')),next((b/'v2.7/main-production/origins').glob('*.parquet'))]
    for p in paths:
        print(p.name,pq.ParquetFile(p).schema_arrow.names,flush=True)
    tiles=[]
    for e in entries:
        if (b/'v2.7/paired/shards'/(e['core']+'.parquet')).exists():
            tiles.append(e)
    print('paired origins',len(tiles),flush=True)
    signatures=Counter()
    for e in (tiles[::20]+entries[::200]):
        for name in ('validation/gaia.csv','detections.csv'):
            file=Path(e['source'])/name
            if file.exists():
                with file.open() as handle:signatures[handle.readline().strip()]+=1
    print(signatures.most_common(5),flush=True)
    print('components',[(len(m[1]),m[3].shape) for m in models],flush=True)
    f=pd.read_parquet(src,columns=['instrument','band','group','survey','reference','is_holdout','native_good'])
    f=f.loc[f.native_good & f.group.isin(groups)]
    table=f.groupby(['survey','instrument','band'],dropna=False).agg(visits=('group','size'),groups=('group','nunique'),sources=('reference','nunique')).reset_index()
    print(table,flush=True)
    save_json(out/'inventory.json',dict(release=digest(w/'release.json'),reference=sha,registry=digest(plan),paired=len(tiles),available=table.fillna('unknown').to_dict('records')))

if __name__=='__main__':
    assert os.environ.get('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
