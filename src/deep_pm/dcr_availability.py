"""Read only availability columns of the preserved v2.7 experiment (no PM outcomes)."""
import argparse
import os
from pathlib import Path

import numpy as np
import pandas as pd

from .io import digest, read_summary, save_json
from .paired_reference_v27 import test_fold as run_fold


KEY = ["core", "slot", "sample"]
CONDITIONS = ["run", "mag", "is_joint_multi"]
COLUMNS = KEY + CONDITIONS + ["model", "chromatic_visits"]


def fit_funnel(rows):
    controls = rows[rows.model.eq("native/base")]
    candidate = rows[rows.model.eq("native/DCR")]
    paired = candidate.merge(controls[KEY + CONDITIONS], on=KEY, suffixes=("", "_base"),
                             validate="one_to_one")
    for name in CONDITIONS:
        equal = paired[name].eq(paired[name + "_base"])
        if not (equal | (paired[name].isna() & paired[name + "_base"].isna())).all():
            raise ValueError("Different paired eligibility: " + name)
    joint = paired.loc[paired.is_joint_multi.eq(True)]
    colour = joint.loc[joint.chromatic_visits.gt(0)]
    qso = colour.loc[colour["sample"].eq("QSO")]
    held = qso.loc[qso.run.map(run_fold).eq(0)]
    stages = [("base", controls), ("candidate", candidate), ("paired", paired),
              ("joint", joint), ("chromatic", colour), ("QSO", qso), ("held_run", held)]
    records = []
    for stage, frame in stages:
        for low in (21, 22):
            part = frame.loc[np.floor(frame.mag).eq(low)]
            records.append(dict(stage=stage, source_r_min=low, rows=len(part),
                                origins=part.core.nunique(), run_values=part.run.nunique()))
    return records


def run(base, output, folder=None):
    if folder is None:
        folder = base / "v2.7/main-production/dcr"
    parent = folder / "private_fresh_parent.parquet"
    seal = read_summary(parent.with_suffix(".json"))
    if digest(parent) != seal["sha"]:
        raise ValueError("Registered external parent changed")
    labels = pd.read_parquet(parent, columns=["core", "sample", "physical_id", "external_r", "graph"])
    if len(labels) != seal["records"] or labels.duplicated(["physical_id", "sample"]).any():
        raise ValueError("Parent identity or row count changed")
    by_core = set(labels.core)
    markers = {p.stem: p for p in (folder / "fits").glob("*.json")}
    if markers.keys() - by_core:
        raise ValueError("Unregistered signed fit origin")
    blocks = []
    unavailable = {}
    for core, path in sorted(markers.items()):
        receipt = read_summary(path)
        if receipt["rows"] == 0:
            if receipt["sha256"] is not None:
                raise ValueError("Unexpected nonempty checksum for zero rows")
            continue
        fits = path.with_suffix(".parquet")
        if not fits.is_file():
            unavailable[core] = receipt
            continue
        if digest(fits) != receipt["sha256"]:
            raise ValueError("Signed fit file changed")
        frame = pd.read_parquet(fits, columns=COLUMNS)
        if len(frame) != receipt["rows"] or set(frame.core) != {core}:
            raise ValueError("Fit origin or row count changed")
        blocks.append(frame)
    rows = pd.concat(blocks, ignore_index=True) if blocks else pd.DataFrame(columns=COLUMNS)
    if rows.duplicated(KEY + ["model"]).any():
        raise ValueError("Duplicate model fit for an endpoint key")
    trial_graph = read_summary(folder / "reference.json")["result"]["graph"]
    labels["completed_origin"] = labels.core.isin(markers.keys() - unavailable.keys())
    labels["trial_graph"] = labels.graph.eq(trial_graph)
    labels["external_r_bin"] = np.floor(labels.external_r)
    groups = ["sample", "external_r_bin", "completed_origin", "trial_graph"]
    support = labels.groupby(groups, dropna=False).agg(
        identities=("physical_id", "count"), origins=("core", "nunique")).reset_index()
    save_json(output, dict(parent_sha=seal["sha"], reference_sha=digest(folder / "reference.json"),
                          signed_origins=len(markers), missing_signed_files=unavailable, missing_origins=sorted(by_core - markers.keys()),
                          parent_by_external_r=support.to_dict("records"),
                          signed_model_rows=len(rows), paired_by_source_r=fit_funnel(rows),
                          scope="Availability only. External r precedes refitting. Source r is available "
                                "in successful fits. Failed pre-fit colour/photometry/time gates require "
                                "native-member replay. Source-level PM values were not read."))


if __name__ == "__main__":
    if not os.environ.get("SLURM_JOB_ID"):
        raise SystemExit("Use an allocated NERSC compute node")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path, help="private availability ledger on project scratch")
    run(Path(os.environ["PSCRATCH"]) / "deep-proper-motion", p.parse_args().output)
