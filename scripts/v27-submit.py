"""Account new allocations against the cumulative v2.6 and v2.7 budget."""
import argparse
from contextlib import redirect_stdout
import fcntl
from io import StringIO
import os
from pathlib import Path
import runpy

AUTHORIZED_HOURS=45.75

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
p.add_argument("--dcr-final",action="store_true")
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
def submit():
    legacy["submit"](project/"v2.7",a.cpus,a.gib,a.minutes,a.name,launcher,a.final,
                     [i for i in a.after.split(",") if i],budget=AUTHORIZED_HOURS-used,reserve=2.,
                     prefix="dpm27",qos=a.qos,required_free=(32,5000))

if a.dcr_final:
    work=project/"v2.7"
    with (work/"private_final_dcr.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        ledger=work/"private_final_dcr_allocations.txt"
        allocations=legacy["OPS"]["accounts"](work)
        claimed=sum(allocations[j][2] for j in ledger.read_text().split()) if ledger.exists() else 0.
        if claimed+a.minutes/60 > 1.0:
            raise ValueError("The prospective DCR allocation exceeds its one-node-hour limit")
        buf=StringIO()
        with redirect_stdout(buf):
            submit()
        line=buf.getvalue().strip()
        job=line.split()[0]
        with ledger.open("a") as f:
            f.write(job+"\n")
        print(line)
else:
    submit()
