"""Run several disjoint registered sparse source ranges on one regular CPU node."""
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys


def run(plan_file):
    work = Path(os.environ["PSCRATCH"]) / "deep-proper-motion/v2.4"
    job = os.environ["SLURM_JOB_ID"]
    plan = json.loads(plan_file.read_text())
    checkout = work / plan["checkout"]
    root = work / "joint"
    with (work / "private_allocations.txt").open("a") as ledger:
        ledger.write(job + "\n")
    os.chdir(checkout)
    if not (checkout / "configs/precision-v03.toml").is_file():
        raise ValueError("Missing frozen scientific checkout")
    history = json.loads((work / "private_production_dispatch.json").read_text())
    ranges = plan["ranges"]
    starts = [r["start"] for r in ranges]
    if len(starts) != len(set(starts)) or any(v % 192 for v in starts):
        raise ValueError("Nonunique registered ranges")
    if sum(r["workers"] for r in ranges) > int(os.environ["SLURM_CPUS_PER_TASK"]):
        raise ValueError("Not enough allocated CPUs")
    if sum(r["pool_gib"] for r in ranges) > 350:
        raise ValueError("Insufficient memory reserve on one CPU node")
    for r in ranges:
        key = f"sources-{r['start']}-{r['stop']}"
        if r["stop"] != r["start"] + 192 or history[key][-1]["job"] != job:
            raise ValueError("Missing matching dispatch")
    warm = None
    if "preloaded_worker" in plan:
        warm = work / plan["preloaded_worker"]
        if sha256(warm.read_bytes()).hexdigest() != plan["preloaded_worker_sha256"]:
            raise ValueError("Preloaded worker content changed")
    running = []
    for r in ranges:
        lo, hi = r["start"], r["stop"]
        log = work / "logs" / f"packed-sources-{job}-{lo}-{hi}.log"
        args = [sys.executable, "-um", "deep_pm.full_coordinate_batch", str(root), "--core-range",
                str(lo), str(hi), "--workers", str(r["workers"]), "--memory-gib", str(r["pool_gib"]),
                "--hours", str(plan["admission_hours"]), "--memory-model", "receipt-validated"]
        if warm:
            args = [sys.executable, "-u", str(warm), str(root), str(lo), str(hi),
                    "--workers", str(r["workers"]), "--memory-gib", str(r["pool_gib"]),
                    "--hours", str(plan["admission_hours"])]
        with log.open("x") as output:
            running.append((lo, hi, subprocess.Popen(args, stdout=output, stderr=subprocess.STDOUT)))
    failures = []
    for lo, hi, child in running:
        rc = child.wait()
        print("Source range", lo, hi, "exit", rc, flush=True)
        if rc:
            failures.append((lo, hi, rc))
    if failures:
        raise RuntimeError(f"Inspect signed partial range outputs: {failures}")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
