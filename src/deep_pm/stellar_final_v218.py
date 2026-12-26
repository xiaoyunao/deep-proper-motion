"""Read the signed private rows once, publish only grouped diagnostics."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import sys,os
import pandas as pd

from . import stellar_floor_v218 as floor, stellar_faint_v218 as faint
from . import stellar_coverage_v218 as coverage, stellar_pairs_v218 as pairs
from .stellar_fit_v218 import B,D,ROOTS,old
from .io import save_json,digest,read_summary


def read(stage):
    src=D/f'audit_{stage}.json'
    paths=[D/f'private_{stage}_{tag}.parquet' for tag in ('pm','visits')]
    assert read_summary(src)['sha']==list(map(digest,paths))
    inputs=dict(audit=digest(src),model=digest(D/'noise.json'),code=[digest(Path(x.__file__)) for x in
                (floor,faint,faint.metrics,pairs,coverage,sys.modules[__name__])])
    dest=D/f'summary_{stage}.json'
    if dest.exists():
        prev=read_summary(dest)
        if prev['inputs']==inputs and all(digest(D/k)==v for k,v in prev['products'].items()):return
    coeff=read_summary(D/'noise.json')['model']
    f=pd.read_parquet(paths[0],use_threads=False)
    a=f[f.task.eq('pm')].copy()
    a['joint']=a.joint.astype(bool)
    a['strict']=a.strict.astype(bool)
    z=pd.read_parquet(paths[1],use_threads=False)
    products={}
    def put(tag,data):
        name=f'{tag}_{stage}.json'
        save_json(D/name,old.clean(data))
        products[name]=digest(D/name)
        print('read',stage,tag,flush=True)
    if stage!='dev':put('check',floor.train(z,fixed=coeff))
    put('scores',coverage.run(f,coeff))
    put('pairs',pairs.run(z))
    put('faint',faint.run(a,stage))
    save_json(dest,dict(inputs=inputs,products=products))


def run(stages):
    assert os.environ['SLURM_JOB_ID'] and digest(B/'v2.12/release.json')==old.BASE
    assert digest(Path(floor.__file__))==read_summary(D/'noise.json')['code']
    with ProcessPoolExecutor(min(4,len(stages)),mp_context=old.get_context('fork')) as pool:
        list(pool.map(read,stages))


if __name__=='__main__':run(sys.argv[1:] or tuple(ROOTS))
