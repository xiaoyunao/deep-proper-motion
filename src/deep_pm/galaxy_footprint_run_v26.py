"""Produce all independent-galaxy motions from the completed visit registry."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import argparse
import os
from pathlib import Path

from . import galaxy_map_v26, held_sky_v26
from .io import save_json


def run(base, workers):
    available=int(os.environ["SLURM_CPUS_PER_TASK"])
    if not 1<=workers<=available:
        raise ValueError("Invalid galaxy-fit parallelism")
    # The hash repartition is constrained by its 10 GB DuckDB buffer. The
    # independent bucket fits then use the remaining physical cores.
    os.environ["SLURM_CPUS_PER_TASK"]=str(min(available,12))
    held_sky_v26.regroup(base)
    failures={}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        pending={pool.submit(held_sky_v26.one,(base,i)):i for i in range(512)}
        for future in as_completed(pending):
            bucket=pending[future]
            try:
                future.result()
            except Exception as err:
                failures[bucket]=f"{type(err).__name__}: {err}"
    if failures:
        work=base/"v2.6"
        save_json(work/"logs"/("galaxy-fit-failures-"+os.environ["SLURM_JOB_ID"]+".json"),failures)
        raise ValueError(f"{len(failures)} incomplete galaxy buckets")
    galaxy_map_v26.run(base)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("workers",type=int)
    a=p.parse_args()
    if not os.getenv("SLURM_JOB_ID"):
        p.error("Use Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",a.workers)
