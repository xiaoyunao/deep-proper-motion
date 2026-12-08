"""Submit a CPU allocation under the remaining v2.4/v2.5 project allowance."""
import argparse
import fcntl
import os
from pathlib import Path
import runpy

BUDGET = 9.443
EXTRA = 0.25  # reserved until the final summary is ready
OPS = runpy.run_path(str(Path(__file__).with_name("dispatch-v24-intake.py")))


def submit(work, cpus, gib, minutes, name, launcher_args, final):
    work.mkdir(parents=True, exist_ok=True)
    (work / "logs").mkdir(exist_ok=True)
    ledger = work / "private_allocations.txt"
    with (work / "private_dispatch.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        usage = OPS["accounts"](work) if ledger.exists() and ledger.stat().st_size else {}
        committed = sum(value[2] for value in usage.values())
        bound = min(256, max(2*cpus, 2*gib))*minutes/15360
        if committed + bound > BUDGET - (0 if final else EXTRA):
            raise ValueError(f"Budget: {committed:.4f} committed plus {bound:.4f} CPU-node-hours")
        if OPS["scratch_fraction"]() >= .95:
            raise ValueError("PScratch quota check")
        argv = ["sbatch","--parsable","-A",os.environ["DPM_ACCOUNT"],"-q","shared","-C","cpu",
                "-N1","-n1","-c",str(cpus),"--mem",f"{gib}G","-t",str(minutes),
                "-J",f"dpm25-{name}","-o",str(work / "logs/%x-%j.log"),*launcher_args]
        job = OPS["command"](*argv).split(";")[0]
        if not job.isdigit():
            raise RuntimeError("No Slurm allocation identifier")
        with ledger.open("a") as f:
            f.write(job+"\n")
        print(job, f"committed before submission {committed:.4f}; reserve {bound:.4f}")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--final", action="store_true")
    p.add_argument("work", type=Path)
    for key in ("name","cpus","gib","minutes"):
        p.add_argument(key, type=str if key == "name" else int)
    p.add_argument("launcher_args", nargs=argparse.REMAINDER)
    a = p.parse_args()
    if min(a.cpus,a.gib,a.minutes) < 1 or not a.launcher_args:
        p.error("Specify positive allocation parameters and a launcher")
    submit(a.work, a.cpus, a.gib, a.minutes, a.name, a.launcher_args, a.final)
