"""Share one allocation between an exceptional origin and a disjoint source wave."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess
import sys


def run(archive,dense,start,stop,workers,dense_workers):
    base=Path(os.environ["PSCRATCH"])/"deep-proper-motion/v2.7"
    job=os.environ["SLURM_JOB_ID"]

    def sources(first,last,n,extra):
        args=[str(archive),"--start",str(first),"--stop",str(last),"--workers",str(n),*extra]
        path=base/"logs"/f"sources-{first}-{last}-{job}.log"
        with path.open("a") as log:
            subprocess.run([sys.executable,"-um","deep_pm.production_targets_v27",*args],
                           check=True,stdout=log,stderr=subprocess.STDOUT)

    with ThreadPoolExecutor(max_workers=2) as pool:
        work=[pool.submit(sources,dense,dense+1,1,["--dense-fit-workers",str(dense_workers)]),
              pool.submit(sources,start,stop,workers,["--disjoint-benchmark"])]
        for child in work:
            child.result()


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("dense",type=int)
    p.add_argument("start",type=int)
    p.add_argument("stop",type=int)
    p.add_argument("--workers",type=int,default=52)
    p.add_argument("--dense-workers",type=int,default=8)
    a=p.parse_args()
    if not os.getenv("SLURM_JOB_ID") or a.workers+a.dense_workers+2>int(os.environ["SLURM_CPUS_PER_TASK"]):
        p.error("Use one Slurm allocation with sufficient compute CPUs")
    if not 0<=a.start<a.stop<=18110 or not 0<=a.dense<18110 or a.start<=a.dense<a.stop:
        p.error("Dense and ordinary origins must be disjoint")
    run(a.archive,a.dense,a.start,a.stop,a.workers,a.dense_workers)
