"""Incremental ground solutions and J2015.5 boundary ownership in the same worker."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import os
from pathlib import Path

from . import boundary_increment_v26 as boundary
from . import incremental_catalogue_v26 as increment
from .io import digest, save_json


def process(task):
    base,index=task
    try:
        candidates=increment.one(task)
        owners=boundary.one(task)
        if candidates["counts"].get("cross_owner_deferred",0)!=owners["deferred"]:
            raise ValueError("Boundary and candidate denominators differ")
        return index, candidates["counts"], owners["with_owner"], None
    except Exception as exc:
        return index, {}, 0, f"{type(exc).__name__}: {exc}"


def run(base,shard,shards,workers):
    root=base/"v2.4/joint"
    entries,_=increment.registry(root)
    indices=[i for i in range(len(entries)) if (i//32)%shards==shard]
    stage=base/"v2.6"
    states=Counter()
    errors={}
    with_owner=0
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for index,counts,owned,error in pool.map(process,[(base,i) for i in indices]):
            if error:
                errors[entries[index]["core"]]=error
            states.update(counts)
            with_owner+=owned
    if errors:
        save_json(stage/"logs"/("increment-errors-"+os.environ["SLURM_JOB_ID"]+".json"),errors)
        raise ValueError(f"{len(errors)} incomplete origins; successful source and ownership shards are reusable")
    save_json(stage/"public"/f"v26_m0_increment_{shard}_of_{shards}_summary.json",dict(
        registry=digest(root/"registration/private_full_coordinate_plan.json"),shard=shard,
        shards=shards,origins=len(indices),states=dict(states),deferred_with_owner=with_owner,
        scope="Interleaved chunks of 32 registered origin cores, before catalogue-wide member and source deduplication."))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("shard","shards","workers"):
        parser.add_argument(name,type=int)
    args=parser.parse_args()
    if not os.getenv("SLURM_JOB_ID") or not 0<=args.shard<args.shards or not 1<=args.workers<=int(os.environ["SLURM_CPUS_PER_TASK"]):
        parser.error("Invalid shard or allocation")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",args.shard,args.shards,args.workers)
