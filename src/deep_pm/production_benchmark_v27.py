"""Run a retained production wave through identity closure and real science."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess
import sys


def run(base,archive,workers,small=False,complete=False,assemble=False,ready_only=False):
    log=base/"v2.7/logs"
    public=base/"v2.7/public"
    job=os.environ["SLURM_JOB_ID"]
    def invoke(module,*args):
        env=dict(os.environ,TMPDIR=str(Path(os.environ["TMPDIR"])/module))
        Path(env["TMPDIR"]).mkdir(exist_ok=True)
        with (log/f"{module}-{job}.log").open("a") as f:
            subprocess.run([sys.executable,"-um","deep_pm."+module,*map(str,args)],check=True,
                           env=env,stdout=f,stderr=subprocess.STDOUT)
    if small:
        invoke("production_reference_v27","small")
        invoke("production_targets_v27",archive,"--workers",workers,"--small")
        return
    if assemble and not (base/"v2.7/main-production/adopted_reference.json").is_file():
        invoke("production_reference_v27","finalize")
    scope="complete" if complete else "ready"
    if not complete and not ready_only and not (public/"v27_production_first_partitions_summary.json").is_file():
        invoke("production_targets_v27",archive,"--workers",workers,"--benchmark")
    invoke("production_closure_v27",scope)
    with ThreadPoolExecutor(max_workers=2) as p:
        tasks=[p.submit(invoke,"production_"+name+"_v27",scope,"--workers",24 if complete and name=="science" else 12)
               for name in ("science","area")
               if not (public/f"v27_production_{name}_{scope}_summary.json").is_file()]
        for future in tasks:
            future.result()
    if complete:
        invoke("production_model_v27","release")
    elif (public/"v27_production_first_partitions_summary.json").is_file():
        invoke("production_cost_v27")


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use NERSC Slurm")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("--workers",type=int,default=20)
    mode=p.add_mutually_exclusive_group()
    mode.add_argument("--small",action="store_true")
    mode.add_argument("--complete",action="store_true")
    mode.add_argument("--ready-only",action="store_true",help="Close and evaluate the frozen set of available origin receipts")
    mode.add_argument("--assemble-reference",action="store_true",
                      help="Validate and assemble completed draws in the same allocation as the retained benchmark")
    a=p.parse_args()
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",a.archive,a.workers,a.small,a.complete,a.assemble_reference,a.ready_only)
