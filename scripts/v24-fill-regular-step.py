"""Fit one unassigned range using spare CPUs and memory of an existing regular fit."""
import argparse
import fcntl
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys


def read(path):
    return json.loads(path.read_text())


def run(work, runner):
    job = os.environ["SLURM_JOB_ID"]
    workers = int(os.environ["SLURM_CPUS_PER_TASK"])
    if workers != 18 or not os.environ["SLURM_STEP_ID"].isdigit():
        raise ValueError("Use a distinct 18-CPU step")
    reply = subprocess.check_output(["sacct", "-XnP", "-j", job, "-o",
                                    "State,Partition,ElapsedRaw,TimelimitRaw,AllocTRES"], text=True)
    state, partition, seconds, minutes, tres = reply.strip().split("|")[:5]
    resources = dict(v.split("=", 1) for v in tres.split(",") if "=" in v)
    if state != "RUNNING" or not partition.startswith("regular_milan") or resources.get("billing") != "256":
        raise ValueError("Expected a running, fully charged Perlmutter CPU node")
    left = int(minutes) - int(seconds)/60
    free = next(l for l in Path("/proc/meminfo").read_text().splitlines() if l.startswith("MemAvailable:"))
    if left < 10 or int(free.split()[1]) < 110 * 1024**2:
        return
    root = work / "joint"
    ledger = work / "private_production_dispatch.json"
    with (work / "private_dispatch.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        history = read(ledger)
        parent = [a for label, attempts in history.items() if label.startswith("sources-")
                  for a in attempts if a["job"] == job]
        if not parent or any(a.get("nested_step") or a.get("packed") for a in parent):
            return
        groups = {tuple(a.get("combined_range", [])) for a in parent}
        if (len(groups) != 1 or not next(iter(groups)) or any(a["workers"] > 100 or
                a["worker_budget_gib"] > 352 for a in parent)):
            return
        inv = read(work / "registration/private_source_wave_resources_v24.json")
        proof = root / "admission/v22_fork_worker_equivalence_summary.json"
        admission = sha256((root/"admission/v24_reference_admission_summary.json").read_bytes()).hexdigest()
        if inv["admission_sha256"] != admission or read(proof)["reference_admission_sha256"] != admission:
            raise ValueError("Changed physical reference or worker validation")
        candidates = [r for r in inv["chunks"]
                      if f"sources-{r['start']}-{r['stop']}" not in history
                      and r["input_gib"] <= min(35, 1.2*left) and r["max_worker_gib"] <= 24]
        if not candidates:
            return
        b = min(candidates, key=lambda r: (r["input_gib"], r["start"]))
        lo, hi = b["start"], b["stop"]
        hours = (left - 4) / 60
        key = f"sources-{lo}-{hi}"
        history[key] = [dict(job=job, progress=0, expected=hi-lo, workers=workers,
                             worker_budget_gib=70, nested_step=os.environ["SLURM_STEP_ID"],
                             independent_allocation=False, preloaded_reference=True)]
        draft = ledger.with_suffix(".tmp")
        draft.write_text(json.dumps(history, indent=2)+"\n")
        draft.replace(ledger)
    print("Registered auxiliary fit", lo, hi, "on fully billed node", job, flush=True)
    os.nice(8)
    os.execv(sys.executable, [sys.executable, "-u", str(runner), str(root), str(lo), str(hi),
                              "--workers", str(workers), "--memory-gib", "70", "--hours", str(hours)])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("verified_worker", type=Path)
    a = p.parse_args()
    run(a.work, a.verified_worker)
