"""One-pass paper statistics from the frozen v2.4 source and validation tables."""
import argparse
import gzip
import json
import os
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd

from .io import digest, save_json

BASELINE = "54c9ce5286b8b74797cf1bcc69c8b177fbcb0f26"
CLOSURE = "b5c98e34788574073ceb16795f91eb9149e7b04925b3fd3b274f7b0f6afd2b9f"


def distribution(x, values, x_edges, y_edges):
    finite = np.isfinite(x) & np.isfinite(values)
    x, values = x[finite], values[finite]
    count = np.histogram2d(x, values, bins=(x_edges, y_edges))[0].astype(int)
    summary = []
    for left, right in zip(x_edges[:-1], x_edges[1:]):
        vector = values[(x >= left) & (x < right)]
        median = np.median(vector) if len(vector) >= 10 else None
        nmad = 1.4826 * np.median(abs(vector - median)) if median is not None else None
        summary.append([len(vector), median, nmad])
    return dict(count=count.tolist(), sample=len(x), displayed=int(count.sum()), trend=summary)


def verified(path, receipt, checksum_key):
    proof = json.loads(receipt.read_text())
    if proof["closure_sha256"] != CLOSURE or digest(path) != proof[checksum_key]:
        raise ValueError(f"Changed frozen input {path.name}")
    return proof


def run(base, output, workers):
    root = base / "joint"
    closure = root / "catalogue/v22_catalogue_ownership_summary.json"
    if digest(closure) != CLOSURE:
        raise ValueError("Incompatible v2.4 source closure")
    accepted = json.loads(closure.read_text())["retained_common_epoch_solutions"]
    support_file = root / "native-area/v24_native_reference_area_40_summary.json"
    support = json.loads(support_file.read_text())
    area = {(int(a), int(d)): float(s) for a, d, _, s in support["cells"]}
    qroot = root / "assessment/qso"
    qpath = qroot / "private_final_spectral_pairing.parquet"
    qcheck = verified(qpath, qroot / "v24_spectral_pairing_summary.json", "private_pair_sha256")
    sroot = root / "assessment/s82"
    spath = sroot / "private_pairs.parquet"
    scheck = verified(spath, sroot / "v24_stripe82_comparison_summary.json", "pair_sha256")
    q = pd.read_parquet(qpath, columns=["reference_r", "ours_pm_e", "ours_pm_n", "nsc_pm_e", "xiao_pm_e"])
    q = q.dropna(subset=["ours_pm_e", "ours_pm_n", "nsc_pm_e", "xiao_pm_e"])
    s = pd.read_parquet(spath, columns=["r", "ours_e", "ours_n", "xiao_e", "nsc_e", "pm_e", "pm_n",
                                        "in_nominal", "time_opportunity"])
    s = s.loc[s.in_nominal & s.time_opportunity].dropna(subset=["ours_e", "ours_n", "xiao_e", "nsc_e"])
    if len(q) != qcheck["strict_three_catalogue"] or len(s) != scheck["total"]["common"]:
        raise ValueError("Frozen common samples do not close")
    with duckdb.connect(str(root / "catalogue/catalogue.duckdb"), read_only=True) as db:
        db.execute("set threads=?", [workers])
        db.execute("set memory_limit='8GB'")
        cells = db.execute("""select floor(ra_deg)::integer as a, least(89,floor(dec_deg))::integer as d,
                                     count(*) as n, median(joint_span) as baseline
                              from accepted group by a,d order by a,d""").fetchall()
    if sum(row[2] for row in cells) != accepted:
        raise ValueError("Sky density loses frozen sources")
    r_edges = np.arange(16, 24.01, .25)
    mu_edges = np.arange(-50., 50.01, .5)
    s_edges = np.arange(-50., 50.01, 1.)
    qso = {axis: distribution(q.reference_r.to_numpy(), q["ours_pm_"+axis].to_numpy(), r_edges, mu_edges)
           for axis in "en"}
    s82 = {}
    for axis in "en":
        estimate, external = s["ours_"+axis].to_numpy(), s["pm_"+axis].to_numpy()
        s82[axis] = dict(motion=distribution(estimate, external, s_edges, s_edges),
                         residual=distribution(estimate, estimate-external, s_edges, s_edges))
    quality = qroot / "v24_qso_quality_summary.json"
    if json.loads(quality.read_text())["pairing_sha256"] != digest(qroot / "v24_spectral_pairing_summary.json"):
        raise ValueError("QSO map references a different population")
    save_json(output, dict(baseline=BASELINE, closure_sha256=CLOSURE,
        input_sha256=dict(qso=qcheck["private_pair_sha256"], s82=scheck["pair_sha256"],
                         area=digest(support_file), qso_quality=digest(quality)),
        bins=dict(qso_r=r_edges.tolist(), qso_pm=mu_edges.tolist(), s82_pm=s_edges.tolist()),
        sky=dict(columns=["lon_low","lat_low","source_count","median_joint_baseline","supported_sqdeg"],
                 cells=[[*row,area.get(tuple(row[:2]),0.)] for row in cells],
                 catalogue=accepted, density_area="0.025 deg native time/reference intersection in each degree cell"),
        qso=dict(parent=len(q), axes=qso), s82=dict(parent=len(s), axes=s82),
        trend_definition="Bins with N>=10 contain [N,median,1.4826 median absolute deviation]; density bounds affect displayed counts only.",
        slurm_job=os.environ["SLURM_JOB_ID"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if not os.getenv("SLURM_JOB_ID") or args.workers not in range(1, int(os.environ["SLURM_CPUS_PER_TASK"])+1):
        parser.error("Use assigned Slurm CPUs")
    run(args.baseline, args.output, args.workers)
