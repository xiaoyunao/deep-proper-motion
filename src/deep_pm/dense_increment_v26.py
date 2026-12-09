"""Fit independent rows from one frozen spherical candidate list on a CPU node."""
import argparse
from collections import deque
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from multiprocessing import get_context
import os
from pathlib import Path
from tempfile import TemporaryDirectory

from . import boundary_increment_v26 as boundary
from . import incremental_catalogue_v26 as increment
from .io import digest, save_json
from .reference_visits_v26 import read


def block(bounds):
    first,last=bounds
    return list(_evaluate(_tracks[first:last]))


def parallel_rows(evaluate, tracks, workers):
    # Fork only after projection, input weights, the neighbour tree and candidate
    # generation are complete. Every child sees the same full competition set.
    # Transfer small ordered blocks so source records and parquet row groups
    # have the same byte representation as in the original serial execution.
    global _evaluate, _tracks
    _evaluate,_tracks=evaluate,tracks
    bounds=iter((i,min(i+256,len(tracks))) for i in range(0,len(tracks),256))
    pending=deque()
    try:
        with ProcessPoolExecutor(max_workers=workers,mp_context=get_context("fork")) as pool:
            for span in bounds:
                pending.append(pool.submit(block,span))
                if len(pending)>=2*workers:
                    yield from pending.popleft().result()
            while pending:
                yield from pending.popleft().result()
    finally:
        del _evaluate,_tracks


def run(base,cores,workers,compare,readback_shard=None):
    entries,_=increment.registry(base/"v2.4/joint")
    lookup={entry["core"]:i for i,entry in enumerate(entries)}
    if len(set(cores))!=len(cores) or set(cores)-lookup.keys():
        raise ValueError("Unknown or repeated production origin")
    work=base/"v2.6"
    if readback_shard is not None and (compare or any((lookup[c]//32)%6!=readback_shard for c in cores)):
        raise ValueError("Readback must refer to the production shard of these origins")
    for core in cores:
        task=(base,lookup[core])
        dispatch=partial(parallel_rows,workers=workers)
        if compare:
            if not (work/"incremental"/(core+".json")).is_file():
                raise ValueError("Parity checks require an already signed serial origin")
            rec=increment.one(task)
            with TemporaryDirectory(dir=os.environ["TMPDIR"]) as folder:
                result=increment.one(task,dispatch=dispatch,output=Path(folder))
                if (result["sha256"]!=rec["sha256"] or result["counts"]!=rec["counts"]
                        or result["reused_finite"]!=rec["reused_finite"]):
                    raise ValueError("Parallel evaluation changed signed ground rows")
            print("identical",core,rec["sha256"],flush=True)
        else:
            result=increment.one(task,dispatch=dispatch)
            gate=boundary.one(task)
            if gate["deferred"]!=result["counts"].get("cross_owner_deferred",0):
                raise ValueError("Missing boundary rows")
            save_json(work/"logs"/("dense-"+core+".json"),
                      dict(core=core,source=result["sha256"],boundary=gate["sha256"],
                           engine=digest(Path(__file__)),workers=workers))
            print("complete",core,flush=True)
    if readback_shard is not None:
        from .footprint_increment_v26 import run as verify
        summary=work/"public"/f"v26_m0_increment_{readback_shard}_of_6_summary.json"
        if summary.exists():
            rec=read(summary)
            plan=base/"v2.4/joint/registration/private_full_coordinate_plan.json"
            if (rec["registry"]!=digest(plan) or rec["shard"]!=readback_shard or
                    rec["origins"]!=sum((i//32)%6==readback_shard for i in range(len(entries)))):
                raise ValueError("Changed original shard completion receipt")
        else:
            verify(base,readback_shard,6,min(12,workers),verify_only=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workers",type=int)
    parser.add_argument("cores",nargs="+")
    parser.add_argument("--compare",action="store_true")
    parser.add_argument("--readback-shard",type=int,choices=range(6))
    args=parser.parse_args()
    if not os.getenv("SLURM_JOB_ID") or not 1<=args.workers<=int(os.environ["SLURM_CPUS_PER_TASK"]):
        parser.error("Use allocated CPUs")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",args.cores,args.workers,args.compare,args.readback_shard)
