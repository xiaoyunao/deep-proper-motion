"""Close disjoint remaining footprint shards on one billed CPU node."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

from .reference_visits_v26 import read

# Bounds follow measured peaks on the 14.3 and 9.6 GiB origins. These work
# assignments are disjoint in source files; only the registered fit is run.
DENSE = {0:"v24_036_084_00",3:"v24_036_086_00"}
SEPARATE = ["v24_036_085_00","v24_035_085_00","v24_037_085_00"]


def run(base, shards):
    work=base/"v2.6"
    cpus=sorted(os.sched_getaffinity(0))
    if len(cpus)<128 or int(os.environ["SLURM_MEM_PER_NODE"])<420*1024:
        raise ValueError("Packed tail requires its registered CPU-node allocation")
    if 5 in shards:
        for core in SEPARATE:
            initial=read(work/"incremental"/(core+".json"))
            bound=read(work/"boundary"/(core+".json"))
            if bound["ticket"]["candidates"]!=initial["sha256"]:
                raise ValueError("Expected the signed dense supplement before sparse readback")
    configs={0:(cpus[:32],155,["dense_increment_v26","16",DENSE[0],"--readback-shard","0"]),
             3:(cpus[32:64],110,["dense_increment_v26","12",DENSE[3],"--readback-shard","3"]),
             5:(cpus[64:128],155,["footprint_increment_v26","5","6","44","--defer",*SEPARATE])}
    handles=[]
    for shard in shards:
        affinity,memory,argv=configs[shard]
        temp=Path(os.environ["TMPDIR"])/str(shard)
        temp.mkdir(parents=True,exist_ok=True)
        env=dict(os.environ,TMPDIR=str(temp),SLURM_CPUS_PER_TASK=str(len(affinity)),
                 SLURM_MEM_PER_NODE=str(memory*1024),OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",
                 MKL_NUM_THREADS="1",NUMEXPR_NUM_THREADS="1")
        logfile=work/"logs"/f"tail-{os.environ['SLURM_JOB_ID']}-{shard}.log"
        with logfile.open("a") as log:
            handle=subprocess.Popen(["taskset","-c",",".join(map(str,affinity)),sys.executable,
                                     "-um","deep_pm."+argv[0],*argv[1:]],env=env,stdout=log,stderr=log)
        handles.append((shard,handle))
    failed=[shard for shard,handle in handles if handle.wait()!=0]
    if failed:
        raise RuntimeError(f"Incomplete tail scopes {failed}; signed sibling origins retained")
    if 5 in shards:
        from .footprint_increment_v26 import run as close
        close(base,5,6,12,verify_only=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shards",type=int,nargs="+",choices=[0,3,5])
    args=parser.parse_args()
    if not os.getenv("SLURM_JOB_ID") or len(set(args.shards))!=len(args.shards):
        parser.error("Use distinct scopes on the allocated CPU node")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",args.shards)
