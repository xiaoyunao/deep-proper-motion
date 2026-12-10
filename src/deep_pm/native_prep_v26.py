"""Prepare disjoint Xiao native-key partitions on a short allocation."""
from concurrent.futures import ProcessPoolExecutor
import os
from pathlib import Path

from .identity_buckets_v26 import candidate, evidence, inputs, per_member, segment, segments
from .reference_visits_v26 import read
from .wide_ownership_input_v26 import signature


def run(base):
    out=base/"v2.6/identity/all-owners"
    # These are immutable input receipts of the same full source membership.
    # The publishing worker independently hashes every origin before accepting them.
    stages=("members","lookup","parent","old")
    bindings={read(out/"compiled-nsc"/stage/"all/receipt.json")["ticket"]["input"] for stage in stages}
    if len(bindings)!=1:
        raise ValueError("Different full source versions")
    binding=bindings.pop()
    root=out/"compiled-xiao"
    with ProcessPoolExecutor(max_workers=4) as pool:
        work=[pool.submit(segment,root,k,"all",binding,inputs,(base,"xiao",k),memory=22) for k in stages]
        sources=[signature(f.result()) for f in work]
    print("Xiao inputs signed",flush=True)
    join,_=segments(root,"candidate",signature(sources),candidate,(root,),16,memory=12)
    reverse,_=segments(root,"per_member",join,per_member,(root,),16,memory=12)
    segments(root,"evidence",signature([reverse,*sources]),evidence,(root,),16,memory=12)
    print("Xiao evidence signed",flush=True)


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
