"""Evaluate the registered endpoints without changing memberships or coefficients."""
from pathlib import Path
import os

import numpy as np
import pandas as pd

from .io import digest, save_json
from .reference_visits_v26 import read


def paired_geometry(folder):
    parts = [pd.read_parquet(p) for p in sorted(folder.glob("leave-group-*.parquet"))]
    frames = [p for p in parts if not p.empty]
    if not frames:
        return {}
    measures = pd.concat(frames).groupby(["kind", "condition", "model"])[["cross", "info", "n"]].sum()
    results = {}
    for kind in measures.index.get_level_values("kind").unique():
        wide = measures.loc[kind].unstack("model").dropna()
        rng = np.random.default_rng(270110)
        def slope_change(g):
            null = abs(g["cross", "null"].sum() / g["info", "null"].sum())
            physical = abs(g["cross", "physical"].sum() / g["info", "physical"].sum())
            return physical - null
        info = wide.loc[:, "info"]
        wide = wide.loc[(info > 0).all(axis=1)]
        if wide.empty:
            continue
        interval = None
        if len(wide) >= 2:
            draws = [slope_change(wide.iloc[rng.integers(len(wide), size=len(wide))]) for _ in range(600)]
            interval = np.quantile(draws, [.025, .975]).tolist()
        results[kind] = dict(groups=len(wide), visits=int(wide["n", "null"].sum()),
                             abs_slope_change=slope_change(wide), interval=interval)
    return results


def pm_criteria(row):
    if row is None:
        return dict(count=0, supported=False, reason="no paired objects")
    low, high = row["paired_interval"]
    if high is None or any(v is None for v in high[:6]):
        return dict(count=row["objects"], supported=False, reason="insufficient independent runs or measurable tail")
    return dict(count=row["objects"], runs=row["runs"], north_zero_improves=high[1] < 0,
                east_within_tolerance=high[0] <= .1,
                scatter_and_tail_within_tolerance=all(v <= .05 for v in high[2:6]),
                supported=high[1] < 0 and high[0] <= .1 and max(high[2:6]) <= .05,
                upper_95=high[:6])


def run(base):
    stage = base / "v2.7"
    robust = stage / "public/v27_robust_validation_summary.json"
    measured = read(robust)["statistics"]
    choices = {}
    for label in ("original", "quality", "strict"):
        folder = stage / "paired" / label
        slope = paired_geometry(folder)
        rows = [r for r in measured if r["sample"] == "QSO" and r["external_origin"]
                and r["instrument_stratum"] == "DECam_grVR" and r["baseline"] == label + "/base"
                and r["alternative"] == label + "/DCR"]
        endpoints = {str(m): pm_criteria(next((r for r in rows if r["lower_mag"] == m), None)) for m in [21, 22]}
        valid_geometry = all(slope.get(k, {}).get("interval") is not None and slope[k]["interval"][1] < 0
                             for k in ("DECam/g", "DECam/r", "DECam/VR"))
        choices[label] = dict(geometry=slope, endpoints=endpoints, joint_geometry_supported=valid_geometry,
                              joint_pm_supported=all(v["supported"] for v in endpoints.values()))
    save_json(stage / "public/v27_registered_endpoints_summary.json",
              dict(robust_sha256=digest(robust), alternatives=choices,
                   scope="Fixed DECam-only candidate, observations in wholly new origins, paired by dominant SDSS run for PM and local night for geometry. Evaluate purity and external stars separately."))


if __name__ == "__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    run(Path(os.environ["PSCRATCH"]) / "deep-proper-motion")
