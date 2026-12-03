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
    elapsed = {}
    for line in allocations.splitlines():
        job, state, seconds, resources = line.split("|")[:4]
        if state.split()[0] not in {"COMPLETED", "TIMEOUT", "CANCELLED", "FAILED", "OUT_OF_MEMORY"}:
            raise ValueError("The selected fit cohort is still running")
        tres = dict(x.split("=", 1) for x in resources.split(",") if "=" in x)
        elapsed[job] = int(seconds)
        charges[job] = elapsed[job] * int(tres["billing"]) / (256 * 3600) if elapsed[job] else 0.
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
    input_per_job = Counter()
    origin_controls = {}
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
        region = "previous_footprint" if entry.get("predecessor") else "extended_footprint"
        for label in ([region, "preselected_r_comparison"] if entry.get("save_r_comparison") else [region]):
            totals = origin_controls.setdefault(label, Counter())
            physical_r = row["physical_r_control_solutions"]
            all_band = row["research_solutions"]
            totals.update(cores=1, all_band=all_band, physical_r=physical_r,
                          legacy_r=row["r_control_solutions"], net=all_band-physical_r,
                          cores_with_positive_net=int(all_band>physical_r),
                          cores_with_zero_net=int(all_band==physical_r),
                          cores_with_negative_net=int(all_band<physical_r))
        size = (Path(entry["source"]) / "detections.csv").stat().st_size
        input_bytes += size
        input_per_job[row["slurm_job"]] += size
        origin += row["research_solutions"]
    full = sum(count == min(192, len(cores) - k * 192) for k, count in by_range.items())
    if sum(v["all_band"] for k,v in origin_controls.items() if k != "preselected_r_comparison") != origin:
        raise ValueError("Old and extended footprint counts do not close")
    inventory_file = work / "registration/private_source_wave_resources_v24.json"
    forecast = None
    if inventory_file.is_file() and input_bytes:
        inv = read(inventory_file)
        if (inv["registration_sha256"] != digest(plan_path) or inv["admission_sha256"] != digest(admission)
                or inv["registered_cores"] != len(cores)):
            raise ValueError("Resource inventory belongs to another footprint")
        total_bytes = sum(round(b["input_gib"] * 2**30) for b in inv["chunks"])
        if total_bytes < input_bytes:
            raise ValueError("Finished input volume exceeds registered input")
        forecast = dict(inventory_sha256=digest(inventory_file), total_input_bytes=total_bytes,
                        bytes_outside_completed_cohort=total_bytes-input_bytes,
                        further_fit_node_hours_at_cohort_rate=(total_bytes-input_bytes)/input_bytes*sum(charges.values()),
                        scope="Input-volume extrapolation at the measured charged rate of this fixed cohort. "
                              "Includes partial and timed-out parents in that rate. Excludes post-fit ownership, "
                              "validation and queue time. Work done by other allocations lies outside this cohort.")
    save_json(output, dict(registered_cores=len(cores), closed_origin_receipts=len(proofs),
              registered_ranges=(len(cores)+191)//192, complete_ranges=full,
              partial_ranges=len(by_range)-full, origin_rows=origin, origin_by_class=dict(by_class),
              normalized_input_bytes_of_closed_cores=input_bytes,
              paid_source_node_hours=sum(charges.values()), distinct_source_allocations=len(charges),
              cores_per_allocation={j:by_job[j] for j in jobs},
              resources_per_allocation={j:dict(input_bytes=input_per_job[j], elapsed_seconds=elapsed[j],
                                               billed_node_hours=charges[j]) for j in jobs},
              fit_volume_forecast=forecast,
              job_set_sha256=digest(jobs_file), registration_sha256=digest(plan_path),
              reference_admission_sha256=digest(admission),
              source_receipt_set_sha256=hashlib.sha256("\n".join(proofs).encode()).hexdigest(),
              origin_r_yield=origin_controls,
              origin_r_scope="All-band and physical-r origin solutions on the same frozen inputs. "
                             "The preselected comparison is an overlapping subset with r rows retained. "
                             "Net is a count difference before ownership, identity validation and spectroscopy.",
              audit_job=os.environ["SLURM_JOB_ID"],
              scope="Frozen set of terminal source allocations including partial batches and nested steps. "
                    "Each origin and billed allocation counted once. Origin rows precede J2015.5 ownership "
                    "and member conflict closure. No count-to-area conversion."))


def measure_storage(root, cohort, output):
    jobs = json.loads(cohort.read_text())
    accepted = set(jobs["cores_per_allocation"])
    plan = root / "registration/private_full_coordinate_plan.json"
    if digest(plan) != jobs["registration_sha256"]:
        raise ValueError("Changed footprint registration")
    counts = dict(cores=0, origin_rows=0, input_bytes=0, science_file_bytes=0,
                  science_link_bytes=0, indexed_cores=0, indexed_rows=0,
                  compact_index_bytes=0, claims_bytes=0, other_index_bytes=0)
    for item in json.loads(plan.read_text())["cores"]:
        core = item["core"]
        folder = root / "sources" / core
        receipt = folder / "v22_source_core_summary.json"
        if not receipt.is_file():
            continue
        source = json.loads(receipt.read_text())
        if source["slurm_job"] not in accepted:
            continue
        if source["core"] != core:
            raise ValueError("Origin mismatch")
        counts["cores"] += 1
        counts["origin_rows"] += source["research_solutions"]
        counts["input_bytes"] += (Path(item["source"]) / "detections.csv").stat().st_size
        for name in source["private_output_sha256"]:
            path = folder / name
            counts["science_link_bytes" if path.is_symlink() else "science_file_bytes"] += path.stat().st_size
        dest = root / "catalogue/index" / core
        index = dest / "private_index_receipt.json"
        if not index.is_file():
            continue
        proof = json.loads(index.read_text())
        if proof["ticket"]["source_summary_sha256"] != digest(receipt) or proof["origin_science"] != source["research_solutions"]:
            raise ValueError("Index and source receipt differ")
        counts["indexed_cores"] += 1
        counts["indexed_rows"] += proof["origin_science"]
        for name in proof["files"]:
            key = {"science.parquet": "compact_index_bytes", "claims.parquet": "claims_bytes"}.get(name, "other_index_bytes")
            counts[key] += (dest / name).stat().st_size
    for key, expected in [("cores", "closed_origin_receipts"), ("origin_rows", "origin_rows"),
                          ("input_bytes", "normalized_input_bytes_of_closed_cores")]:
        if counts[key] != jobs[expected]:
            raise ValueError("Frozen cohort total changed: " + key)
    save_json(output, dict(counts, cohort_sha256=digest(cohort), job=os.environ["SLURM_JOB_ID"],
              scope="Logical bytes of signed origin products and completed index products. Linked science volume separate. Input includes halo. The index may cover a smaller number of rows; global conflict partitions, database, scratch spill and validation are additional."))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("output", type=Path)
    audit = p.add_mutually_exclusive_group()
    audit.add_argument("--completed", nargs=3, metavar=("START","STOP","JOB"))
    audit.add_argument("--closed-jobs", type=Path)
    audit.add_argument("--storage-cohort", type=Path)
    a = p.parse_args()
    if not os.getenv("SLURM_JOB_ID"):
        p.error("Use Slurm")
    if a.storage_cohort:
        measure_storage(a.work / "joint", a.storage_cohort, a.output)
    elif a.closed_jobs:
        closed_jobs(a.work, a.output, a.closed_jobs)
    elif a.completed:
        start, stop, job = a.completed
        check(a.work, a.output, int(start), int(stop), job)
    else:
        inventory(a.work, a.output)
