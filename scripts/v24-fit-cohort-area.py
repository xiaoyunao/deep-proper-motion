"""Measure reference/time support inside signed origin cells of a terminal fit cohort."""
import argparse
import hashlib
import json
import os
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

from deep_pm.footprint_output_area_v24 import owner_grid
from deep_pm.io import digest, save_json


def supported(root, boxes, bins):
    native = root / "native-area"
    receipt = native / f"v24_native_reference_area_{bins}_summary.json"
    support = json.loads(receipt.read_text())
    points = native / f"private_supported_points_{bins}.parquet"
    if digest(points) != support["private_points_sha256"]:
        raise ValueError("Changed native reference support")
    grid = owner_grid(boxes, bins)
    edges = np.arange(180 * bins + 1) / bins - 90
    weights = np.rad2deg(np.diff(np.sin(np.deg2rad(edges)))) / bins
    areas = np.zeros(3)
    for batch in pq.ParquetFile(points).iter_batches(batch_size=250000):
        pid = batch.column(0).to_numpy()
        usable = batch.column(1).to_numpy(zero_copy_only=False)
        tile, sub = np.divmod(pid[usable], bins**2)
        y = tile // 360 * bins + sub // bins
        x = tile % 360 * bins + sub % bins
        areas += np.bincount(grid[y, x], weights=weights[y], minlength=3)
    np.testing.assert_allclose(areas.sum(), support["reference_and_time_sqdeg"], rtol=2e-10)
    return dict(resolution_deg=1 / bins, completed_sqdeg=areas[1:].sum(),
                previous_footprint_completed_sqdeg=areas[1], extension_completed_sqdeg=areas[2],
                full_supported_sqdeg=areas.sum(), native_receipt_sha256=digest(receipt))


def run(root, cohort, output):
    frozen = json.loads(cohort.read_text())
    registration = root / "registration/private_full_coordinate_plan.json"
    if digest(registration) != frozen["registration_sha256"]:
        raise ValueError("Changed fit registration")
    proofs, boxes = [], []
    for entry in json.loads(registration.read_text())["cores"]:
        path = root / "sources" / entry["core"] / "v22_source_core_summary.json"
        if path.is_file() and json.loads(path.read_text())["slurm_job"] in frozen["cores_per_allocation"]:
            proofs.append(digest(path))
            boxes.append((entry["spec"], 1 if entry.get("predecessor") else 2))
    signature = hashlib.sha256("\n".join(proofs).encode()).hexdigest()
    if signature != frozen["source_receipt_set_sha256"] or len(boxes) != frozen["closed_origin_receipts"]:
        raise ValueError("Different set of fitted origins")
    save_json(output, dict(cohort_sha256=digest(cohort), origin_receipts=len(boxes),
                           source_receipt_set_sha256=signature, slurm_job=os.environ["SLURM_JOB_ID"],
                           native_area=[supported(root, boxes, bins) for bins in (20, 40)],
                           scope="Native common-reference and time support within fitted origin "
                                 "rectangles. Includes zero-yield fits. Final J2015.5 "
                                 "ownership, productive area and validation are separate."))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("cohort", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    if not os.environ.get("SLURM_JOB_ID"):
        p.error("Run in a Slurm allocation")
    run(a.root, a.cohort, a.output)
