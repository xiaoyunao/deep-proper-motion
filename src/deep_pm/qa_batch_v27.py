"""Pack independent, already registered v2.7 validations into one CPU allocation."""
from datetime import datetime, timezone
import os
from pathlib import Path
import subprocess
import sys
from time import monotonic

from .io import save_json


def main():
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    stage=Path(os.environ["PSCRATCH"])/"deep-proper-motion/v2.7"
    archive="/global/cfs/cdirs/cosmo/data/sdss/dr17/eboss"
    # Separate spill and output roots allow completed validation shards to
    # survive an unrelated task's failure on the same allocated node.
    stages={
        "lineage":("identity_probe_v27",[]),
        "spectra":("reference_classes_v27",["/global/cfs/cdirs/desi/spectro/redux/iron/zcatalog/v1/zall-pix-iron.fits",
                                         archive,"--workers","16"]),
        "new_modes":("broad_transfer_v27",[archive,"--workers","20"]),
        "small_reference":("reference_graph_v27",["--calibration-only"]),
        "endpoints":("adoption_v27",[]),
    }
    names=sys.argv[1:] or list(stages)
    if len(names)!=len(set(names)) or not set(names)<=stages.keys():
        raise ValueError("Unknown or repeated validation")
    job=os.environ["SLURM_JOB_ID"]
    result={}
    tasks={}
    for name in names:
        module,args=stages[name]
        temp=Path(os.environ["TMPDIR"])/name
        temp.mkdir(exist_ok=True)
        env=dict(os.environ,TMPDIR=str(temp))
        if name=="small_reference":
            env["SLURM_CPUS_PER_TASK"]="12"
        start=monotonic()
        with (stage/"logs"/f"packed-{name}-{job}.log").open("x") as logfile:
            tasks[name]=subprocess.Popen([sys.executable,"-um","deep_pm."+module,*args],
                                         env=env,stdout=logfile,stderr=subprocess.STDOUT),start
    for name,(process,start) in tasks.items():
        result[name]=dict(returncode=process.wait(),seconds_until_readback=monotonic()-start)
        print("QA",name,result[name],flush=True)
    save_json(stage/"public/v27_packed_qa_status_summary.json",dict(results=result,reported_utc=datetime.now(timezone.utc).isoformat()))
    if any(v["returncode"] for v in result.values()):
        raise SystemExit("Inspect failed validators; completed receipts are reusable.")


if __name__=="__main__":
    main()
