"""Submit a CPU allocation under the remaining v2.4/v2.5 project allowance."""
import argparse
import fcntl
import os
from pathlib import Path
import runpy
import re

BUDGET = 9.443
EXTRA = 0.25  # reserved until the final summary is ready
OPS = runpy.run_path(str(Path(__file__).with_name("dispatch-v24-intake.py")))


def submit(work, cpus, gib, minutes, name, launcher_args, final, after, *,
           budget=BUDGET, reserve=EXTRA, prefix='dpm25', qos='shared', required_free=None):
    work.mkdir(parents=True, exist_ok=True)
    (work / "logs").mkdir(exist_ok=True)
    ledger = work / "private_allocations.txt"
    with (work / "private_dispatch.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        usage = OPS["accounts"](work) if ledger.exists() and ledger.stat().st_size else {}
        committed = sum(value[2] for value in usage.values())
        units = min(256, max(2*cpus, 2*gib)) if qos == "shared" else 256
        bound = units*minutes/15360
        if committed + bound > budget - (0 if final else reserve):
            raise ValueError(f"Budget: {committed:.4f} committed plus {bound:.4f} CPU-node-hours")
        if required_free is None:
            if OPS["scratch_fraction"]() >= .95:
                raise ValueError("PScratch quota check")
        else:
            quota=OPS["command"]("lfs","quota","-u",os.environ["USER"],os.environ["PSCRATCH"])
            match=re.search(r"^\s*(\d+)\s+(\d+)\s+\d+\s+-\s+(\d+)\s+(\d+)\s+\d+\s+-\s*$",quota,re.M)
            if not match:
                raise ValueError("Cannot verify available PScratch blocks and inodes")
            used,limit,files,file_limit=map(int,match.groups())
            free_gib,inodes=required_free
            if limit-used<free_gib*1024**2 or file_limit-files<inodes:
                raise ValueError("Insufficient headroom for the registered final readback")
        if after and not all(job in usage for job in after):
            raise ValueError("Dependency must already be in this stage's allocation ledger")
        dependencies = ["--dependency=afterok:"+":".join(after),"--kill-on-invalid-dep=yes"] if after else []
        argv = ["sbatch",*dependencies,"--parsable","-A",os.environ["DPM_ACCOUNT"],"-q",qos,"-C","cpu",
                "-N1","-n1","-c",str(cpus),"--mem",f"{gib}G","-t",str(minutes),
                "-J",f"{prefix}-{name}","-o",str(work / "logs/%x-%j.log"),*launcher_args]
        job = OPS["command"](*argv).split(";")[0]
        if not job.isdigit():
            raise RuntimeError("No Slurm allocation identifier")
        with ledger.open("a") as f:
            f.write(job+"\n")
        print(job, f"committed before submission {committed:.4f}; reserve {bound:.4f}")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--final", action="store_true")
    p.add_argument("--after", default="", help="Comma-delimited successful parent allocations")
    p.add_argument("work", type=Path)
    for key in ("name","cpus","gib","minutes"):
        p.add_argument(key, type=str if key == "name" else int)
    p.add_argument("launcher_args", nargs=argparse.REMAINDER)
    a = p.parse_args()
    if min(a.cpus,a.gib,a.minutes) < 1 or not a.launcher_args:
        p.error("Specify positive allocation parameters and a launcher")
    if a.after and not re.fullmatch(r"\d+(,\d+)*",a.after):
        p.error("Use comma-delimited Slurm allocation IDs")
    submit(a.work, a.cpus, a.gib, a.minutes, a.name, a.launcher_args, a.final, a.after.split(",") if a.after else [])
