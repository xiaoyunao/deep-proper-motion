"""Finish independent readouts on one allocated node and sign the single master."""
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from . import faint_motion_v28, motion_nulls_v28, motion_release_v28
from .io import digest, read_summary


def run(base):
    work = base / 'v2.8/adoption/science'
    readback_sha = digest(work / 'readback.json')
    tasks = [(work / 'faint_motion.json', faint_motion_v28.run),
             (work / 'stationary_motion.json', motion_nulls_v28.run)]
    with ProcessPoolExecutor(max_workers=2) as pool:
        jobs = [pool.submit(worker, base) for path, worker in tasks
                if not path.exists() or read_summary(path)['readback'] != readback_sha]
        for job in jobs:
            job.result()
    motion_release_v28.run(base)


if __name__ == '__main__':
    if not os.environ.get('SLURM_JOB_ID'):
        raise SystemExit('Use Slurm')
    run(Path(os.environ['PSCRATCH']) / 'deep-proper-motion')
