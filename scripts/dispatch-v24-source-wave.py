"""Submit disjoint frozen source ranges using measured memory and charged-node headroom."""
import argparse
import fcntl
import json
import math
from pathlib import Path
import runpy
import time


def read(path):
    return json.loads(path.read_text())


def resources(batch):
    peak = batch["max_worker_gib"]
    if peak > 86:
        # The dense 209 GiB worker cannot run with the usual 86 GiB pooled limit.
        # Leave over a third of a 476 GiB regular node outside the reservation.
        return "regular", 48, None, max(300, math.ceil(peak + 10)), 150
    # Shared-node pilots measured 88–192 closed cores in 41–44 minutes
    # for sparse ranges and 192 in 34–58 minutes on 144 GiB for denser data.
    # Keep the frozen per-worker bounds; only change the pool size and wall time.
    if batch["input_gib"] <= 20 and peak <= 40:
        return "shared", 18, 64, 54, 110
    if batch["input_gib"] <= 40 and peak <= 72:
        return "shared", 24, 96, 82, 115
    return "shared", 40, 144, 122, 125


def submit(args, inventory):
    w = args.work
    root = w / "joint"
    ledger = w / "private_production_dispatch.json"
    ops = runpy.run_path(str(args.accounting))
    with (w / "private_dispatch.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        history = read(ledger)
        usage = ops["accounts"](w)
        active = {job for job, (state, _, _) in usage.items() if state in ops["ACTIVE"]}
        underway = sum(a["job"] in active for label, attempts in history.items()
                       if label.startswith("sources-") for a in attempts)
        if underway >= args.concurrent:
            return "running"
        remaining = [b for b in inventory["chunks"] if
                     f"sources-{b['start']}-{b['stop']}" not in history]
        if not remaining:
            return "all ranges registered"
        if ops["scratch_fraction"]() >= .95:
            return "quota-review"
        spent = sum(v[2] for v in usage.values())
        # Give the oversized worker a full-node range early, retaining every core.
        # The rest follow registration order. Retries stay with the main controller.
        remaining.sort(key=lambda b: (b["max_worker_gib"] <= 86, b["start"]))
        for batch in remaining:
            lo, hi = batch["start"], batch["stop"]
            qos, cpus, mem, worker_budget, minutes = resources(batch)
            if worker_budget > 375:
                print("Range needs a measured larger worker allocation", lo, hi, flush=True)
                continue
            bound = minutes/60 if qos == "regular" else max(cpus, 2*mem)*minutes/(256*60)
            if spent + bound > 48:
                continue
            cmd = ["sbatch","--parsable","-A",args.account,"-q",qos,"-C","cpu","-N1","-n1",
                   "-c",str(cpus),"-t",str(minutes),"-J","dpm24-sources","-o",str(w/"logs/production-%j.log")]
            if mem is not None:
                cmd.extend(["--mem",f"{mem}G"])
            hours = max(.25,(minutes-12)/60)
            cmd.extend([str(args.launcher), "full_coordinate_batch", str(root), "--core-range", str(lo), str(hi),
                        "--workers", str(cpus), "--memory-gib", str(worker_budget), "--hours", str(hours),
                        "--memory-model", "receipt-validated"])
            job = ops["command"](*cmd).split(";")[0]
            if not job.isdigit():
                raise RuntimeError("Unconfirmed Slurm allocation")
            label = f"sources-{lo}-{hi}"
            with (w/"private_allocations.txt").open("a") as receipt:
                receipt.write(job+"\n")
            history[label] = [dict(job=job, progress=0, expected=hi-lo, worker_budget_gib=worker_budget,
                                   workers=cpus, qos=qos, wall_minutes=minutes, source_wave=True)]
            ops["save"](ledger,history)
            spent += bound
            underway += 1
            print("Submitted", label, job, qos, cpus, worker_budget, minutes, round(spent,3), flush=True)
            if underway >= args.concurrent:
                break
        return "running" if underway else "budget or allocation review"


def main():
    import hashlib
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("work","launcher","accounting","inventory","first_range"):
        parser.add_argument(name,type=Path)
    parser.add_argument("account")
    parser.add_argument("--concurrent",type=int,default=10)
    parser.add_argument("--watch",action="store_true")
    a = parser.parse_args()
    if a.concurrent < 1:
        parser.error("Set a positive maximum simultaneous range count")
    inv = read(a.inventory)
    root = a.work/"joint"
    admitted = root/"admission/v24_reference_admission_summary.json"
    pilot = read(a.first_range)
    if (hashlib.sha256(admitted.read_bytes()).hexdigest() != inv["admission_sha256"]
            or inv["admission_sha256"] != pilot["reference_admission_sha256"]
            or inv["registration_sha256"] != read(admitted)["graph_registration_sha256"]
            or not (root/"held-validation/component-0000/v22_complete_reference_validation_summary.json").is_file()
            or pilot["core_checks"] != pilot["stop"]-pilot["start"] or pilot["preownership_rows"] < 1):
        raise ValueError("Need a verified common reference and a completed blind source range")
    expected = list(range(0,inv["registered_cores"],192))
    if ([x["start"] for x in inv["chunks"]] != expected or
            any(x["stop"]!=min(x["start"]+192,inv["registered_cores"]) for x in inv["chunks"])):
        raise ValueError("Changed registered source range boundaries")
    last = None
    while True:
        try:
            state = submit(a,inv)
        except RuntimeError as exc:
            if not a.watch or str(exc)!="Waiting for complete Slurm accounting":
                raise
            state = "waiting for Slurm accounting"
        if state != last:
            print(state,flush=True)
            last = state
        if not a.watch or state in ("all ranges registered","quota-review","budget or allocation review"):
            break
        time.sleep(120)


if __name__ == "__main__":
    main()
