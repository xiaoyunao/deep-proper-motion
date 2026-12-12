"""Finish the registered DCR endpoint in a separate, dependency-bound directory."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import argparse
import os

import pandas as pd

from . import dcr_availability, final_dcr_v27
from .io import digest, read_summary, save_json


def run(base, archive, workers):
    prior = base / "v2.7/main-production/dcr"
    out = base / "v2.8/dcr-registered"
    (out / "fits").mkdir(parents=True, exist_ok=True)
    parent = prior / "private_fresh_parent.parquet"
    if digest(parent) != read_summary(parent.with_suffix(".json"))["sha"]:
        raise ValueError("Frozen parent changed")
    for name in ("reference.json", "component-0.npz", "private_fresh_parent.parquet", "private_fresh_parent.json"):
        link = out / name
        if not link.is_symlink():
            link.symlink_to(prior / name)
        if link.resolve() != (prior / name).resolve():
            raise ValueError("Unexpected validation dependency")
    final_dcr_v27.trial_models(base, out)
    entries = {r["core"]: r for r in read_summary(base / "v2.4/joint/registration/private_full_coordinate_plan.json")["cores"]}
    frame = pd.read_parquet(parent)
    tasks = []
    for core, rows in frame.groupby("core"):
        marker = prior / "fits" / (core + ".json")
        notes = read_summary(marker) if marker.exists() else None
        if notes is not None and notes["rows"] and not marker.with_suffix(".parquet").is_file():
            # Never follow a dangling v2.8 link when regenerating an old product.
            for p in (marker, marker.with_suffix(".parquet")):
                link = out / "fits" / p.name
                if link.is_symlink():
                    if Path(os.readlink(str(link))) != p:
                        raise ValueError("Unexpected dependency in repair directory")
                    link.unlink()
            tasks.append((base, entries[core], rows, archive, out))
        elif notes is not None:
            for p in ([marker, marker.with_suffix(".parquet")] if notes["rows"] else [marker]):
                link = out / "fits" / p.name
                if not link.is_symlink():
                    link.symlink_to(p)
                if link.resolve() != p.resolve():
                    raise ValueError("Unexpected registered shard")
        else:
            tasks.append((base, entries[core], rows, archive, out))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for result in pool.map(final_dcr_v27.one, tasks, chunksize=1):
            print("Registered origin complete", result is not None, flush=True)
    for marker in (prior / "fits").glob("*.json"):
        restored = read_summary(out / "fits" / marker.name)
        if restored != read_summary(marker):
            raise ValueError("Recomputed shard differs from historical receipt: " + marker.stem)
    dcr_availability.run(base, out / "availability.json", folder=out)
    marks = sorted((out / "fits").glob("*.json"))
    if {p.stem for p in marks} != set(frame.core):
        raise ValueError("Unclosed DCR origin set")
    tables = [pd.read_parquet(p.with_suffix(".parquet")) for p in marks if read_summary(p)["rows"]]
    rows = pd.concat(tables, ignore_index=True)
    tables, endpoint, passed = final_dcr_v27.motion_endpoints(rows)
    save_json(out / "registered_endpoint.json", dict(parent_sha=digest(parent),
              reference_sha=digest(out / "reference.json"), origins=len(marks), model_rows=len(rows),
              sample_tables=tables, endpoint=endpoint, passes_pm=passed,
              scope="Original frozen trial reference; production-frame transfer evaluated separately"))


if __name__ == "__main__":
    if not os.environ.get("SLURM_JOB_ID"):
        raise SystemExit("Requires NERSC allocation")
    parser = argparse.ArgumentParser()
    parser.add_argument("archive", type=Path)
    parser.add_argument("--workers", type=int, default=12)
    args = parser.parse_args()
    run(Path(os.environ["PSCRATCH"]) / "deep-proper-motion", args.archive, args.workers)
