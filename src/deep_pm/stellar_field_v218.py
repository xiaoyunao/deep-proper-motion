"""Materialize only the archived T knots needed on the extra footprint."""
import os
from pathlib import Path

import pandas as pd

from . import stellar_field_v217 as grid, stellar_early_v216 as old
from .io import digest,read_summary,save_json

D=old.B/'v2.18'


def run():
    assert os.environ['SLURM_JOB_ID'] and digest(old.B/'v2.12/release.json')==old.BASE
    grid.D=D
    grid.LOOKUP.clear()
    path=D/'extra/private_join.parquet'
    sha=digest(path)
    assert sha==read_summary(D/'intake.json')['sha']
    sign=dict(sources=[sha],base=old.BASE,code=digest(Path(grid.__file__)),
              protocol=digest(Path('docs/protocol_v218.md')))
    if (D/'field.json').is_file():
        assert sign.items()<=read_summary(D/'field.json').items()
        return
    old.prod.setup(old.B)
    data=pd.read_parquet(path,columns=['ra_deg','dec_deg','gi0','group','component'],
                         filters=[('sample','in',grid.TAGS)])
    components={}
    for k,g in data.groupby('component'):
        key=D/f'grid_{k}.json'
        if not key.exists():
            grid.component(int(k),g)
            save_json(key,dict(**sign,component=digest(D/f'component_{k}.json')))
        assert read_summary(key)==dict(**sign,component=digest(D/f'component_{k}.json'))
        components[str(k)]=read_summary(D/f'component_{k}.json')
    assert components
    save_json(D/'field.json',dict(components=components,**sign))


if __name__=='__main__':run()
