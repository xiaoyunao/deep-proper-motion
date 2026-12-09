"""Register disjoint M0 extension jobs after the S82 and ordinary closure controls."""
import argparse
import json
import os
from pathlib import Path
import runpy
import subprocess

# Parent jobs are supplied from verified allocation receipts. The entire
# optional extension is kept distinct from the canonical v2.4 catalogue.
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--after",nargs="+",required=True)
    p.add_argument("--execute",action="store_true")
    p.add_argument("--whole-node",action="store_true",
                   help="Fit candidates and resolve boundaries in the same physical-node worker")
    p.add_argument("--count",type=int,default=12)
    a=p.parse_args()
    if not 1<=a.count<=24:
        p.error("Count must be between one and 24")
    here=Path(__file__).resolve().parent.parent
    work=Path(os.environ["PSCRATCH"])/"deep-proper-motion/v2.6"
    base=work.parent/"v2.4/joint"
    entries=json.loads((base/"registration/private_full_coordinate_plan.json").read_text())["cores"]
    signed=work/("private_full_increment_nodes.json" if a.whole_node else "private_full_increment_dispatch.json")
    if a.whole_node and (work/"private_full_increment_dispatch.json").exists():
        raise ValueError("Inspect the existing contiguous-shard dispatch before scheduling overlapping origins")
    if not a.whole_node and (work/"private_full_increment_nodes.json").exists():
        raise ValueError("Inspect the existing interleaved-shard dispatch before scheduling overlapping origins")
    cpus,gib,workers,qos=(256,440,64,"regular") if a.whole_node else (32,64,26,"shared")
    prior=json.loads(signed.read_text()) if signed.exists() else {}
    submit=runpy.run_path(str(here/"scripts/v25-submit.py"))["submit"]
    dependencies = a.after
    if a.execute:
        ledger = set((work/"private_allocations.txt").read_text().splitlines())
        if any(not job.isdigit() or job not in ledger for job in a.after):
            raise ValueError("Dependency is absent from this stage's allocation ledger")
        accounting = subprocess.check_output(["sacct","-nPX","-j",",".join(a.after),
                                               "-o","JobIDRaw,State,ExitCode"],text=True)
        # Completed parents can age out of slurmctld while their final receipts
        # and sacct states persist. Keep every other dependency in Slurm.
        completed = {row[0] for line in accounting.splitlines()
                     if len(row := line.split("|"))>=3 and row[1:3]==["COMPLETED","0:0"]}
        dependencies = [job for job in a.after if job not in completed]
    for i in range(a.count):
        lo=len(entries)*i//a.count
        hi=len(entries)*(i+1)//a.count
        key=f"{i}/{a.count}" if a.whole_node else f"{lo}-{hi}"
        if a.whole_node and any(not k.endswith("/"+str(a.count)) for k in prior):
            raise ValueError("A registered interleaved partition cannot change shard count")
        if key in prior:
            print(key,prior[key])
            continue
        args=[str(here/"scripts/v26-worker.sh"),str(here),"incremental_catalogue_v26","all",str(lo),str(hi),"26"]
        if a.whole_node:
            args=[str(here/"scripts/v26-worker.sh"),str(here),"footprint_increment_v26",str(i),str(a.count),str(workers)]
        if not a.execute:
            print(key,cpus,"CPU",gib,"GiB 150 min",qos,flush=True)
            continue
        import io
        from contextlib import redirect_stdout
        out=io.StringIO()
        with redirect_stdout(out):
            submit(work,cpus,gib,150,"inc-"+str(i),args,False,dependencies,budget=40.,reserve=2.,prefix="dpm26",qos=qos)
        job=out.getvalue().split()[0]
        if not job.isdigit():
            raise RuntimeError("Expected a Slurm allocation")
        prior[key]=job
        temp=signed.with_suffix(".part")
        temp.write_text(json.dumps(prior,indent=2))
        temp.replace(signed)
        print(key,job,flush=True)
