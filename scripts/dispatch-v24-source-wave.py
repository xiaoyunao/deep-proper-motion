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


def regular_packs(remaining):
    """Combine only adjoining, unassigned registration ranges on a full CPU node."""
    group = []
    size = 0.
    for batch in sorted(remaining, key=lambda b: b["start"]):
        if group and (group[-1]["stop"] != batch["start"] or len(group) >= 5
                      or size + batch["input_gib"] > 60):
            yield group
            group, size = [], 0.
        group.append(batch)
        size += batch["input_gib"]
    if group:
        yield group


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
        warm = getattr(args, "warm_launcher", None)
        source_jobs = {a["job"] for label, attempts in history.items()
                       if label.startswith("sources-") for a in attempts}
        underway = len(source_jobs & active)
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
        groups = regular_packs(remaining) if warm else ([b] for b in remaining)
        for group in groups:
            lo, hi = group[0]["start"], group[-1]["stop"]
            if warm:
                size = sum(b["input_gib"] for b in group)
                # The first 53.5 GiB packed allocation used 36.5 minutes.
                # Include startup/drain time and keep all completed core receipts.
                minutes = min(150, max(25, math.ceil(12 + size)))
                qos, cpus, mem, worker_budget = "regular", 96, None, 350
                if max(b["max_worker_gib"] for b in group) > worker_budget:
                    continue
            else:
                qos, cpus, mem, worker_budget, minutes = resources(group[0])
            if worker_budget > 375:
                print("Range needs a measured larger worker allocation", lo, hi, flush=True)
                continue
            bound = minutes/60 if qos == "regular" else max(cpus, 2*mem)*minutes/(256*60)
            if spent + bound > 48:
                continue
            # Perlmutter counts two hardware threads per physical core. A regular
            # CPU node is fully billed even when the scientific pool has fewer workers.
            allocation_cpus = 256 if warm else cpus
            cmd = ["sbatch","--parsable","-A",args.account,"-q",qos,"-C","cpu","-N1","-n1",
                   "-c",str(allocation_cpus),"-t",str(minutes),"-J","dpm24-sources","-o",str(w/"logs/production-%j.log")]
            if mem is not None:
                cmd.extend(["--mem",f"{mem}G"])
            hours = max(.25,(minutes-12)/60)
            fit_args = ["--workers", str(cpus), "--memory-gib", str(worker_budget), "--hours", str(hours)]
            if warm:
                cmd.extend([str(warm), str(lo), str(hi), *fit_args])
            else:
                cmd.extend([str(args.launcher), "full_coordinate_batch", str(root), "--core-range",
                            str(lo), str(hi), *fit_args, "--memory-model", "receipt-validated"])
            job = ops["command"](*cmd).split(";")[0]
            if not job.isdigit():
                raise RuntimeError("Unconfirmed Slurm allocation")
            with (w/"private_allocations.txt").open("a") as receipt:
                receipt.write(job+"\n")
            for batch in group:
                label = f"sources-{batch['start']}-{batch['stop']}"
                attempt = dict(job=job, progress=0, expected=batch["stop"]-batch["start"],
                               worker_budget_gib=worker_budget, workers=cpus, qos=qos,
                               wall_minutes=minutes, source_wave=True, requested_logical_cpus=allocation_cpus)
                if warm:
                    attempt.update(combined_range=[lo,hi], preloaded_reference=True)
                history[label] = [attempt]
            ops["save"](ledger,history)
            spent += bound
            underway += 1
            print("Submitted", lo, hi, job, qos, cpus, worker_budget, minutes, round(spent,3), flush=True)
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
    parser.add_argument("--warm-launcher", type=Path,
                        help="Use the verified preloaded worker on adjoining ranges in a regular CPU allocation")
    a = parser.parse_args()
    if a.concurrent < 1:
        parser.error("Set a positive maximum simultaneous range count")
    inv = read(a.inventory)
    root = a.work/"joint"
    admitted = root/"admission/v24_reference_admission_summary.json"
    if a.warm_launcher:
        proof = read(root / "admission/v22_fork_worker_equivalence_summary.json")
        if (not a.warm_launcher.is_file() or not proof["all_scientific_outputs_decompressed_byte_identical"]
                or proof["source_cores"] < 3 or proof["scientific_solutions"] <= 0
                or proof["reference_admission_sha256"] != hashlib.sha256(admitted.read_bytes()).hexdigest()):
            raise ValueError("Preloaded workers require the current real-source comparison")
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
