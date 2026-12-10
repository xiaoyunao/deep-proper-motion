"""Run a retained production wave through identity closure and real science."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess
import sys


def run(base,archive,workers):
    d=base/"v2.7/main-production"
    log=base/"v2.7/logs"
    job=os.environ["SLURM_JOB_ID"]
    def invoke(module,*args):
        env=dict(os.environ,TMPDIR=str(Path(os.environ["TMPDIR"])/module))
        Path(env["TMPDIR"]).mkdir(exist_ok=True)
        with (log/f"{module}-{job}.log").open("a") as f:
            subprocess.run([sys.executable,"-um","deep_pm."+module,*map(str,args)],check=True,
                           env=env,stdout=f,stderr=subprocess.STDOUT)
    invoke("production_targets_v27",archive,"--workers",workers,"--benchmark")
    invoke("production_closure_v27","ready")
    with ThreadPoolExecutor(max_workers=2) as p:
        tasks=[p.submit(invoke,"production_science_v27","ready","--workers",12),
               p.submit(invoke,"production_area_v27","ready","--workers",12)]
        for future in tasks:
            future.result()
    invoke("production_cost_v27")


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use NERSC Slurm")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("--workers",type=int,default=20)
    a=p.parse_args()
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",a.archive,a.workers)
