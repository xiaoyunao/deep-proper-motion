"""Bounded CPU jobs for historical inference. Never open sealed outcomes here."""
import os, sys, multiprocessing as mp
from pathlib import Path
import pandas as pd
from .stellar_replay_v219 import D,B,replay,archive
from .io import digest,read_summary,save_json
from .unified_model_v212 import clean


def groups(stage):
    from . import stellar_groups_v219 as sp
    src=D/f'private_{stage}.parquet'
    sha=digest(src)
    assert sha==read_summary(D/f'replay_{stage}.json')['sha']
    dest=D/f'groups_{stage}.json'
    if dest.exists():
        assert read_summary(dest)['input']==sha
        return
    dev=read_summary(D/'groups_dev.json') if stage!='dev' else None
    f=pd.read_parquet(src,filters=[('sample','in',['QSO','held'])],use_threads=False)
    out=sp.run(stage,f,dev)
    out.update(input=sha,worker=digest(Path(sp.__file__)))
    save_json(dest,clean(out))
    print('groups done',stage,flush=True)


def call(target,*args):
    p=mp.get_context('fork').Process(target=target,args=args)
    p.start()
    return p


def run(stages):
    assert os.environ['SLURM_JOB_ID'] and digest(B/'v2.12/release.json')==archive.old.BASE
    assert set(stages)<=set(archive.ROOTS)
    post=[]
    for stage in stages:
        job=call(replay,stage)
        job.join()
        if job.exitcode:raise RuntimeError('replay '+stage)
        if stage!='dev' and post:post[0].join()
        post.append(call(groups,stage))
    for job in post:job.join()
    assert not any(p.exitcode for p in post)


if __name__=='__main__':run(sys.argv[1:] or tuple(archive.ROOTS))
