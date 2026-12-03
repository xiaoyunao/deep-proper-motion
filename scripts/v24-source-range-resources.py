"""Measure the registered source batch inputs and verify the first completed fit ranges."""
import argparse
import hashlib
import json
import os
from collections import Counter
from pathlib import Path

import numpy as np

from deep_pm.io import digest, save_json


def read(path):
    return json.loads(path.read_text())


def inventory(work, output):
    root = work / "joint"
    plan_file = root / "registration/private_full_coordinate_plan.json"
    plan = read(plan_file)
    admission = root / "admission/v24_reference_admission_summary.json"
    graph = read(admission)
    if digest(plan_file) != graph["graph_registration_sha256"] or not graph["consistent_physical_groups_and_covariance"]:
        raise ValueError("Unadmitted footprint")
    rows = []
    for start in range(0, len(plan["cores"]), 192):
        cores = plan["cores"][start:start+192]
        sizes, bounds = [], []
        for core in cores:
            size = (Path(core["source"]) / "detections.csv").stat().st_size / 2**30
            receipt = read(root / "input" / core["core"] / "v22_reference_input_core_summary.json")
            bound = 2 + 1.5 * min(45*size + 1, receipt["peak_rss_mib"] / 1024)
            sizes.append(size)
            bounds.append(bound)
        rows.append(dict(start=start, stop=start+len(cores), input_gib=sum(sizes), maximum_input_gib=max(sizes),
                         max_worker_gib=max(bounds), median_worker_gib=float(np.median(bounds)),
                         p90_worker_gib=float(np.quantile(bounds,.9)), previous_fits=sum(
                             bool(c.get("fit") or c.get("predecessor")) for c in cores)))
    save_json(output, dict(registration_sha256=digest(plan_file), admission_sha256=digest(admission),
                           registered_cores=len(plan["cores"]), chunks=rows, slurm_job=os.environ["SLURM_JOB_ID"],
                           scope="Scheduling estimates using the frozen worker's conservative memory formula; GiB."))


def check(work, output, start, stop, job):
    root = work / "joint"
    admission = root / "admission/v24_reference_admission_summary.json"
    graphs = read(admission)
    plan_file = root / "registration/private_full_coordinate_plan.json"
    if digest(plan_file) != graphs["graph_registration_sha256"]:
        raise ValueError("Changed registration")
    cores = read(plan_file)["cores"][start:stop]
    batch = root / "batch" / f"component-range-{start}-{stop}" / job / "v22_source_batch_summary.json"
    result = read(batch)
    if result["completed_core_checks"] != len(cores) or result["failed_cores"] or result["undispatched_cores"]:
        raise ValueError("Source range did not close")
    refs = {}
    kinds = Counter()
    total = 0
    for entry in cores:
        label = entry["core"]
        path = root / "sources" / label / "v22_source_core_summary.json"
        row = read(path)
        ticket = row["ticket"]
        if row["core"] != label or ticket["spectral_evaluation"] != "after-global-closure":
            raise ValueError("Changed blind evaluation or cell")
        if any(graphs["graphs"].get(k) != v for k,v in ticket["graphs"].items()):
            raise ValueError("Core used another reference solution")
        refs[label] = digest(path)
        kinds.update(row["by_class"])
        total += row["research_solutions"]
    if sum(kinds.values()) != total:
        raise ValueError("Origin class counts do not add up")
    save_json(output, dict(start=start, stop=stop, core_checks=len(cores), preownership_rows=total,
                          preownership_by_class=dict(kinds), batch_sha256=digest(batch),
                          source_receipt_set_sha256=hashlib.sha256("\n".join(refs.values()).encode()).hexdigest(),
                          reference_admission_sha256=digest(admission), elapsed_seconds=result["elapsed_seconds"],
                          workers=result["maximum_workers"], memory_budget_gib=result["memory_budget_gib"],
                          slurm_job=job, audit_slurm_job=os.environ["SLURM_JOB_ID"],
                          scope="Completed origin cells. The rows precede global ownership, de-duplication and spectroscopy."))


def closed_jobs(work, output, jobs_file):
    """Count each origin once, including saved cores of timed-out allocations."""
    import subprocess

    jobs = read(jobs_file)
    if not jobs or len(jobs) != len(set(jobs)) or not all(j.isdigit() for j in jobs):
        raise ValueError("Invalid frozen list of Slurm jobs")
    allocations = subprocess.check_output(
        ["sacct", "-nPX", "-j", ",".join(jobs), "-o", "JobIDRaw,State,ElapsedRaw,AllocTRES"],
        text=True,
    )
    charges = {}
    for line in allocations.splitlines():
        job, state, seconds, resources = line.split("|")[:4]
        if state.split()[0] not in {"COMPLETED", "TIMEOUT", "CANCELLED", "FAILED", "OUT_OF_MEMORY"}:
            raise ValueError("The selected fit cohort is still running")
        tres = dict(x.split("=", 1) for x in resources.split(",") if "=" in x)
        charges[job] = int(seconds) * int(tres["billing"]) / (256 * 3600)
    if set(charges) != set(jobs):
        raise ValueError("Incomplete Slurm accounting")
    root = work / "joint"
    plan_path = root / "registration/private_full_coordinate_plan.json"
    admission = root / "admission/v24_reference_admission_summary.json"
    graphs = read(admission)
    if digest(plan_path) != graphs["graph_registration_sha256"]:
        raise ValueError("Changed registration")
    cores = read(plan_path)["cores"]
    proofs, by_class, by_range = [], Counter(), Counter()
    by_job = Counter()
    input_bytes = origin = 0
    seen = set()
    for i, entry in enumerate(cores):
        name = entry["core"]
        if name in seen:
            raise ValueError("Repeated physical origin")
        seen.add(name)
        path = root / "sources" / name / "v22_source_core_summary.json"
        if not path.is_file():
            continue
        row = read(path)
        if row["slurm_job"] not in charges:
            continue
        ticket = row["ticket"]
        if row["core"] != name or ticket["spectral_evaluation"] != "after-global-closure":
            raise ValueError("Changed blind sample")
        if any(graphs["graphs"].get(k) != v for k, v in ticket["graphs"].items()):
            raise ValueError("Changed physical reference")
        if sum(row["by_class"].values()) != row["research_solutions"]:
            raise ValueError("Origin membership count differs")
        proofs.append(digest(path))
        by_range[i//192] += 1
        by_job[row["slurm_job"]] += 1
        by_class.update(row["by_class"])
        input_bytes += (Path(entry["source"]) / "detections.csv").stat().st_size
        origin += row["research_solutions"]
    full = sum(count == min(192, len(cores) - k * 192) for k, count in by_range.items())
    save_json(output, dict(registered_cores=len(cores), closed_origin_receipts=len(proofs),
              registered_ranges=(len(cores)+191)//192, complete_ranges=full,
              partial_ranges=len(by_range)-full, origin_rows=origin, origin_by_class=dict(by_class),
              normalized_input_bytes_of_closed_cores=input_bytes,
              paid_source_node_hours=sum(charges.values()), distinct_source_allocations=len(charges),
              cores_per_allocation={j:by_job[j] for j in jobs},
              job_set_sha256=digest(jobs_file), registration_sha256=digest(plan_path),
              reference_admission_sha256=digest(admission),
              source_receipt_set_sha256=hashlib.sha256("\n".join(proofs).encode()).hexdigest(),
              audit_job=os.environ["SLURM_JOB_ID"],
              scope="Frozen set of terminal source allocations including partial batches and nested steps. "
                    "Each origin and billed allocation counted once. Origin rows precede J2015.5 ownership "
                    "and member conflict closure. No count-to-area conversion."))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--completed", nargs=3, metavar=("START","STOP","JOB"))
    p.add_argument("--closed-jobs", type=Path)
    a = p.parse_args()
    if not os.getenv("SLURM_JOB_ID"):
        p.error("Use Slurm")
    if a.completed and a.closed_jobs:
        p.error("Choose one source audit")
    if a.closed_jobs:
        closed_jobs(a.work, a.output, a.closed_jobs)
    elif a.completed:
        start, stop, job = a.completed
        check(a.work, a.output, int(start), int(stop), job)
    else:
        inventory(a.work, a.output)
