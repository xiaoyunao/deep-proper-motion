"""Register disjoint M0 extension jobs after the S82 and ordinary closure controls."""
import argparse
import json
import os
from pathlib import Path
import runpy
import sys

# Parent jobs are supplied from verified allocation receipts. The entire
# optional extension is kept distinct from the canonical v2.4 catalogue.
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--after",nargs="+",required=True)
    p.add_argument("--execute",action="store_true")
    p.add_argument("--count",type=int,default=12)
    a=p.parse_args()
    if not 1<=a.count<=24:
        p.error("Count must be between one and 24")
    here=Path(__file__).resolve().parent.parent
    work=Path(os.environ["PSCRATCH"])/"deep-proper-motion/v2.6"
    base=work.parent/"v2.4/joint"
    entries=json.loads((base/"registration/private_full_coordinate_plan.json").read_text())["cores"]
    signed=work/"private_full_increment_dispatch.json"
    prior=json.loads(signed.read_text()) if signed.exists() else {}
    submit=runpy.run_path(str(here/"scripts/v25-submit.py"))["submit"]
    for i in range(a.count):
        lo=len(entries)*i//a.count
        hi=len(entries)*(i+1)//a.count
        key=f"{lo}-{hi}"
        if key in prior:
            print(key,prior[key])
            continue
        args=[str(here/"scripts/v26-worker.sh"),str(here),"incremental_catalogue_v26","all",str(lo),str(hi),"26"]
        if not a.execute:
            print(key,"32 CPU 64 GiB 150 min",flush=True)
            continue
        import io
        from contextlib import redirect_stdout
        out=io.StringIO()
        with redirect_stdout(out):
            submit(work,32,64,150,"inc-"+str(i),args,False,a.after,budget=40.,reserve=2.,prefix="dpm26")
        job=out.getvalue().split()[0]
        if not job.isdigit():
            raise RuntimeError("Expected a Slurm allocation")
        prior[key]=job
        temp=signed.with_suffix(".part")
        temp.write_text(json.dumps(prior,indent=2))
        temp.replace(signed)
        print(key,job,flush=True)
