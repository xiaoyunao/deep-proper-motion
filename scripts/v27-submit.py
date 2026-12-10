"""Account new allocations against the cumulative v2.6 and v2.7 budget."""
import argparse
import os
from pathlib import Path
import runpy

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--final",action="store_true")
p.add_argument("--after",default="",help="Existing successful stage parent IDs, comma-delimited")
p.add_argument("--qos",choices=["regular","shared","debug"],default="regular")
p.add_argument("name")
p.add_argument("cpus",type=int)
p.add_argument("gib",type=int)
p.add_argument("minutes",type=int)
p.add_argument("module")
p.add_argument("arguments",nargs=argparse.REMAINDER)
a=p.parse_args()
if min(a.cpus,a.gib,a.minutes)<1 or a.cpus>256 or (a.qos=="debug" and a.minutes>30):
    p.error("Invalid allocation")
project=Path(os.environ["PSCRATCH"])/"deep-proper-motion"
checkout=Path(__file__).resolve().parents[1]
legacy=runpy.run_path(str(checkout/"scripts/v25-submit.py"))
prior=legacy["OPS"]["accounts"](project/"v2.6")
if any(state in legacy["OPS"]["ACTIVE"] for state,_,_ in prior.values()):
    raise RuntimeError("Previous-stage allocations still active")
used=sum(charged for _,charged,_ in prior.values())
launcher=[str(checkout/"scripts/v27-worker.sh"),str(checkout),a.module,*a.arguments]
legacy["submit"](project/"v2.7",a.cpus,a.gib,a.minutes,a.name,launcher,a.final,[i for i in a.after.split(",") if i],
                 budget=40-used,reserve=2.,prefix="dpm27",qos=a.qos,required_free=(32,5000))
