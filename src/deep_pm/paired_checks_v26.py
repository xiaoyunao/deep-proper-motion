"""Run disjoint frozen validation cohorts together on one Perlmutter CPU node."""
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess
import sys

from .io import digest, save_json


def run(base, legacy, resume=False):
    work = base / "v2.6"
    # Each child gets its own CPU allowance. Total workers stay within one
    # node; large DuckDB scans and the high-density S82 fits use separate files.
    tasks = [
        ("s82", 44, "incremental_catalogue_v26", ["s82", "0", "397", "44"], "increment_s82_0_397"),
        ("spectral", 14, "matterhorn_strict_v26", [str(legacy)], "matterhorn_strict"),
        ("variance", 10, "variance_footprint_v26", [], "error_budget"),
        ("challenge", 8, "motion_rescue_v26", [], "motion_challenge"),
        ("ordinary", 8, "motion_ordinary_v26", [], "motion_ordinary"),
        ("boundaries", 4, "boundary_increment_v26", ["ordinary", "0", "8", "4"], "boundary_ordinary_0_8"),
    ]
    if resume:
        tasks = [
            ("s82", 22, "incremental_catalogue_v26", ["s82", "0", "397", "22"], "increment_s82_0_397"),
            ("challenge", 8, "motion_rescue_v26", [], "motion_challenge"),
        ]
    if sum(t[1] for t in tasks) > int(os.environ["SLURM_CPUS_PER_TASK"]):
        raise ValueError("Insufficient cores for co-scheduled tasks")

    def check(task):
        name, cpus, module, args, summary = task
        target = work / "public" / ("v26_" + summary + "_summary.json")
        env = dict(os.environ, SLURM_CPUS_PER_TASK=str(cpus), OMP_NUM_THREADS="1",
                   OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
        tmp = Path(env["TMPDIR"]) / name
        tmp.mkdir(parents=True, exist_ok=True)
        env["TMPDIR"] = str(tmp)
        with (work / "logs" / (name + "-" + env["SLURM_JOB_ID"] + ".log")).open("a") as log:
            job = subprocess.run([sys.executable, "-um", "deep_pm." + module, *args],
                                 env=env, stdout=log, stderr=subprocess.STDOUT)
        proof = {"exit": job.returncode, "output": digest(target) if job.returncode == 0 and target.exists() else None}
        save_json(work / "logs" / (name + "-" + env["SLURM_JOB_ID"] + ".json"), proof)
        return name, proof

    with ThreadPoolExecutor(max_workers=len(tasks)) as pool:
        states = dict(pool.map(check, tasks))
    if any(p["exit"] or not p["output"] for p in states.values()):
        raise RuntimeError("Inspect the separate receipts for " + ", ".join(k for k,v in states.items() if v["exit"] or not v["output"]))


if __name__ == "__main__":
    if not os.getenv("SLURM_JOB_ID") or len(sys.argv) != 2:
        raise SystemExit("Supply the frozen legacy FITS inside a Slurm CPU allocation")
    run(Path(os.environ["PSCRATCH"]) / "deep-proper-motion", Path(sys.argv[1]), resume=sys.argv[1] == "--resume")
