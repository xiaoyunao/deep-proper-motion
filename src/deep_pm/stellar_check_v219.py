"""Read-only release probes and historical (non-sealed) P2 controls."""
import os, sys, multiprocessing as mp
from pathlib import Path
from .stellar_seal_v219 import D, fresh
from .io import digest,save_json,read_summary
from .unified_model_v212 import clean


def task(name):
    print('begin',name,flush=True)
    dest=D/(name+'.json')
    if dest.exists() and not read_summary(dest).get('errors'):return
    if name=='p0':
        from . import release_p0_v219 as mod
        value=mod.run()
        assert not value['errors']
    elif name=='cluster':
        from . import stellar_groups_v219 as mod
        value=mod.cluster()
    elif name=='gaia':
        from . import stellar_gaia_v219 as mod
        value=mod.run()
    else:raise ValueError(name)
    save_json(dest,clean(value))
    print('completed',name,flush=True)


def run(names):
    assert os.environ['SLURM_JOB_ID'] and digest(fresh.B/'v2.12/release.json')==fresh.BASE
    assert read_summary(D/'footprint.json')['anchor']==fresh.BASE
    jobs=[mp.get_context('fork').Process(target=task,args=(x,)) for x in names]
    for job in jobs:job.start()
    for job in jobs:job.join()
    assert not any(job.exitcode for job in jobs)


if __name__=='__main__':run(sys.argv[1:] or ['p0','cluster','gaia'])
