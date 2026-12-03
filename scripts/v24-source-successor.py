"""Advance the frozen source batches once and register a finite Slurm successor."""
import argparse
import fcntl
import os
from pathlib import Path
import runpy
import subprocess
import sys


def advance(work, launcher, wave, accounting, callback, account, warm_launcher=None, concurrent=12):
    ops = runpy.run_path(str(accounting))
    # Concurrent local monitors share private_dispatch.lock with the wave.
    # This separate lock prevents manual recovery from creating two successors.
    with (work / "private_source_successor.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        prior = work / "private_source_successor.json"
        usage = ops["accounts"](work)
        if prior.exists():
            job = ops["summary"](prior)["job"]
            if usage[job][0] in ops["ACTIVE"] and job != os.getenv("SLURM_JOB_ID"):
                print("Already armed", job)
                return
        command = [sys.executable, str(wave), str(work), str(launcher), str(accounting),
                   str(work / "registration/private_source_wave_resources_v24.json"),
                   str(work / "registration/v24_first_new_source_range_summary.json"),
                   account, "--concurrent", str(concurrent)]
        if warm_launcher:
            command.extend(["--warm-launcher", str(warm_launcher)])
        subprocess.run(command, check=True)
        with (work / "private_dispatch.lock").open("a") as dispatch:
            fcntl.flock(dispatch, fcntl.LOCK_EX)
            history = ops["summary"](work / "private_production_dispatch.json")
            inventory = ops["summary"](work / "registration/private_source_wave_resources_v24.json")
            if all(f"sources-{c['start']}-{c['stop']}" in history for c in inventory["chunks"]):
                print("All frozen ranges registered")
                return
            usage = ops["accounts"](work)
            active = [(a["job"], usage[a["job"]][0]) for k, attempts in history.items()
                      if k.startswith("sources-") for a in attempts if usage[a["job"]][0] in ops["ACTIVE"]]
            if not active or ops["scratch_fraction"]() >= .95:
                print("Inspect resource or quota ledger")
                return
            minutes, gib = 8, 2
            reserved = sum(row[2] for row in usage.values())
            if reserved + 2 * gib * minutes / (256 * 60) > 48:
                print("Insufficient headroom for a successor")
                return
            dependency = min(active, key=lambda pair: (pair[1] != "RUNNING", int(pair[0])))[0]
            job = ops["command"]("sbatch", "--parsable", "-A", account, "-C", "cpu", "-q", "shared",
                                 "-N1", "-n1", "-c", "1", "--mem", f"{gib}G", "-t", str(minutes),
                                 "--dependency", f"afterany:{dependency}", "-J", "dpm24-next",
                                 "-o", str(work / "logs/source-successor-%j.log"), str(callback)).split(";")[0]
            if not job.isdigit():
                raise RuntimeError("Unconfirmed Slurm successor")
            with (work / "private_allocations.txt").open("a") as f:
                f.write(job + "\n")
            ops["save"](prior, dict(job=job, after=dependency, reserved_before=reserved))
            print("Registered", job, "after", dependency)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "launcher", "wave", "accounting", "callback"):
        parser.add_argument(name, type=Path)
    parser.add_argument("account")
    parser.add_argument("--warm-launcher", type=Path)
    parser.add_argument("--concurrent", type=int, default=12)
    args = parser.parse_args()
    if args.concurrent < 1:
        parser.error("Set a positive allocation count")
    advance(args.work, args.launcher, args.wave, args.accounting, args.callback, args.account,
            args.warm_launcher, args.concurrent)
