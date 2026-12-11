"""Recover signed missing origins with memory-weighted concurrency in one allocation."""
import argparse
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from math import ceil
from multiprocessing import get_context
import os
from pathlib import Path
from time import monotonic

from .incremental_catalogue_v26 import registry
from .io import digest, save_json
from .production_targets_v27 import context, one, owner_index
from .reference_visits_v26 import read


def run(base,archive,cpus,memory,scope,dense_fit_workers):
    start=monotonic()
    stage=base/"v2.7"
    root=stage/"main-production"
    folder=root/"origins"
    job=os.environ["SLURM_JOB_ID"]
    plan=base/"v2.4/joint/registration/private_full_coordinate_plan.json"
    frozen=root/"terminal_source_inventory.json"
    manifest=read(frozen)
    if manifest["registry"]!=digest(plan) or manifest["reference"]!=digest(root/"adopted_reference.json"):
        raise ValueError("The frozen recovery list no longer matches the adopted inventory")
    entries,_=registry(base/"v2.4/joint")
    pending=[]
    for origin in manifest["remaining"]:
        i=origin["index"]
        e=entries[i]
        size=(Path(e["source"])/"detections.csv").stat().st_size
        if e["core"]!=origin["core"] or size!=origin["normalized_input_bytes"]:
            raise ValueError("Changed recovery origin or normalized input size")
        if (folder/(e["core"]+".json")).exists():
            continue
        gib=size/2**30
        dense=gib>5
        if (scope=="dense" and not dense) or (scope=="standard" and dense):
            continue
        fit_workers=dense_fit_workers if dense else 1
        # The retained 14.31 GiB input used about 104 GiB before packing.
        # Charge the same estimate during both ingest and ordered fitting.
        pending.append((i,ceil(8*gib+1),fit_workers))
    pending.sort(key=lambda r:(-r[1],r[0]))
    if any(r[1]>memory or r[2]+int(r[2]>1)>cpus for r in pending):
        raise ValueError("A recovery origin exceeds the allocation envelope")
    context(base,False)
    owner_index(base/"v2.4/joint")
    active={}
    receipts={}
    failures=[]
    with ProcessPoolExecutor(max_workers=min(cpus,len(pending) or 1),mp_context=get_context("fork")) as pool:
        while pending or active:
            mem_left=memory-sum(r[1] for r in active.values())
            cpu_left=cpus-sum(r[2]+int(r[2]>1) for r in active.values())
            for task in pending[:]:
                i,weight,workers=task
                cost=workers+int(workers>1)
                if weight<=mem_left and cost<=cpu_left:
                    pending.remove(task)
                    active[pool.submit(one,(base,i,archive,False,workers))]=task
                    mem_left-=weight
                    cpu_left-=cost
                    if workers>1:
                        print(f"Dense origin {i} started, estimated memory {weight} GiB",flush=True)
            for future in wait(active,return_when=FIRST_COMPLETED).done:
                i,_,workers=active.pop(future)
                try:
                    receipts[i]=future.result()
                except Exception as exc:
                    failures.append(i)
                    print(f"Recovery origin {i} failed: {exc!r}",flush=True)
                else:
                    if workers>1 or len(receipts)%50==0:
                        print(f"Recovery origin {i} signed; {len(receipts)} completed",flush=True)
    save_json(stage/"public"/f"v27_production_origins_tail_{job}_summary.json",dict(
        parent_allocation=job,workers=cpus,scope=scope,dense_fit_workers=dense_fit_workers,
        fresh_origins=len(receipts),failed_origins=len(failures),
        fresh_cpu_seconds=sum(r["cpu_seconds"] for r in receipts.values()),
        fresh_input_bytes=sum(r["source_bytes"] for r in receipts.values()),
        wall_seconds=monotonic()-start,signed_checkpoint=digest(frozen)))
    if failures:
        raise RuntimeError(f"{len(failures)} unclosed origins; signed outputs retained")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("--cpus",type=int,default=96)
    p.add_argument("--memory",type=int,default=425,help="GiB budget for concurrent origin inputs")
    p.add_argument("--scope",choices=["all","dense","standard"],default="all",
                   help="Partition the frozen roster at 5 GiB into disjoint allocation scopes")
    p.add_argument("--dense-fit-workers",type=int,default=10)
    a=p.parse_args()
    if (not os.getenv("SLURM_JOB_ID") or not 1<=a.cpus<int(os.environ["SLURM_CPUS_PER_TASK"])
            or a.memory<1 or a.dense_fit_workers<1):
        p.error("Use one Slurm allocation with a bounded worker budget")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",a.archive,a.cpus,a.memory,a.scope,a.dense_fit_workers)
