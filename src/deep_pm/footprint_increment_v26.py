"""Incremental ground solutions and J2015.5 boundary ownership in the same worker."""
import argparse
from collections import Counter
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
import os
import resource
from time import monotonic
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


def memory_bounded_results(pool, base, entries, indices, workers, budget_gib, *, verify_only=False):
    # Stripe 82 produced >15 GiB RSS for individual children. The registered
    # footprint contains CSVs up to 25.2 GiB, with a median below 0.1 GiB.
    # Keep contiguous inputs for cache locality, but limit outstanding memory
    # as well as the worker count. Failed tasks still release their reservation.
    pending={}
    used=0.
    ordered=iter(indices)
    index=next(ordered,None)
    while pending or index is not None:
        while index is not None and len(pending)<workers:
            source=Path(entries[index]["source"])/"detections.csv"
            cost=1. if verify_only else 4.+10.*source.stat().st_size/(1<<30)
            if cost>budget_gib:
                yield index,{},0,f"Input needs a dedicated memory allocation ({cost:.1f} GiB estimated)"
                index=next(ordered,None)
                continue
            if used+cost>budget_gib:
                break
            pending[pool.submit(process,(base,index))]=cost
            used+=cost
            index=next(ordered,None)
        if pending:
            completed,_=wait(pending,return_when=FIRST_COMPLETED)
            for future in completed:
                used-=pending.pop(future)
                yield future.result()


def run(base,shard,shards,workers,*,defer=(),verify_only=False):
    root=base/"v2.4/joint"
    entries,_=increment.registry(root)
    indices=[i for i in range(len(entries)) if (i//32)%shards==shard]
    stage=base/"v2.6"
    if defer:
        if len(defer)!=len(set(defer)) or set(defer)-{entries[i]["core"] for i in indices}:
            raise ValueError("Dense origins must be distinct members of this shard")
        indices=[i for i in indices if entries[i]["core"] not in defer]
    if verify_only:
        missing=[entries[i]["core"] for i in indices if not all(
            (stage/part/(entries[i]["core"]+".json")).is_file() for part in ("incremental","boundary"))]
        if missing:
            raise ValueError(f"Missing {len(missing)} signed origins before final readback")
    states=Counter()
    errors={}
    with_owner=0
    started=monotonic()
    # Leave 25% for shared reference data, worker reuse and filesystem buffers.
    budget_gib=.75*int(os.environ["SLURM_MEM_PER_NODE"])/1024
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for index,counts,owned,error in memory_bounded_results(
                pool,base,entries,indices,workers,budget_gib,verify_only=verify_only):
            if error:
                errors[entries[index]["core"]]=error
            states.update(counts)
            with_owner+=owned
    if errors:
        save_json(stage/"logs"/("increment-errors-"+os.environ["SLURM_JOB_ID"]+".json"),errors)
        raise ValueError(f"{len(errors)} incomplete origins; successful source and ownership shards are reusable")
    summary=stage/"public"/f"v26_m0_increment_{shard}_of_{shards}_summary.json"
    if defer:
        summary=stage/"logs"/("sparse-shard-"+os.environ["SLURM_JOB_ID"]+".json")
    save_json(summary,dict(
        wall_seconds=monotonic()-started,signed_readback_only=verify_only,worker_peak_rss_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
        worker_budget_gib=budget_gib,max_workers=workers,registry=digest(root/"registration/private_full_coordinate_plan.json"),shard=shard,
        shards=shards,origins=len(indices),states=dict(states),deferred_with_owner=with_owner,
        scope="Interleaved chunks of 32 registered origin cores, before catalogue-wide member and source deduplication."))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("shard","shards","workers"):
        parser.add_argument(name,type=int)
    group=parser.add_mutually_exclusive_group()
    group.add_argument("--defer",nargs="+",default=(),metavar="CORE",help="Separate dense origins with their own allocations")
    group.add_argument("--verify-only",action="store_true",help="Require every signed input before publishing the shard summary")
    args=parser.parse_args()
    if not os.getenv("SLURM_JOB_ID") or not 0<=args.shard<args.shards or not 1<=args.workers<=int(os.environ["SLURM_CPUS_PER_TASK"]):
        parser.error("Invalid shard or allocation")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",args.shard,args.shards,args.workers,defer=args.defer,verify_only=args.verify_only)
