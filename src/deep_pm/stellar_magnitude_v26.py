"""Magnitude-dependent recovery and PM differences on a fixed S82 HLC parent."""
import argparse
import os
from pathlib import Path

import numpy as np
import pandas as pd

from .io import digest, save_json
from .reference_visits_v26 import read
from .stripe82_comparison_v24 import binomial, stats


def run(base, global_owners):
    stage = base / "v2.6"
    scope = "all-owners" if global_owners else "s82"
    tag = "all_owners" if global_owners else "final"
    field = stage / "closure" / scope / "private_hlc_increment.parquet"
    receipt = read(stage / "public" / f"v26_stripe82_{tag}_summary.json")
    if digest(field) != receipt["private_pairs"]:
        raise ValueError("Changed HLC comparison")
    stars = pd.read_parquet(field)
    if stars.identity.duplicated().any():
        raise ValueError("HLC denominator must contain unique stars")
    bins = []
    for lo in np.arange(20, 23, .25):
        t = stars.loc[stars.r.ge(lo) & stars.r.lt(lo + .25)]
        original = t.ours_e.notna() & t.ours_n.notna()
        retained = t["mode"].eq("frozen_m0") if global_owners else original
        new = t.long_joint.fillna(False) & (~retained if global_owners else ~original)
        bins.append(dict(lo=lo, hi=lo+.25, opportunity=len(t),
                         original=binomial(original.sum(),len(t)),
                         expanded=binomial((retained|new).sum(),len(t)),
                         before_delta=stats(t[original],"ours"), new_delta=stats(t[new],"inc")))
    original_sum = sum(b["before"]["k"] for b in receipt["bins"].values())
    expanded_sum = sum(b["expanded_long"]["k"] for b in receipt["bins"].values())
    if (sum(r["original"]["k"] for r in bins), sum(r["expanded"]["k"] for r in bins)) != (original_sum,expanded_sum):
        raise ValueError("Quarter-magnitude partitions disagree with published coarse counts")
    save_json(stage/"public"/f"v26_hlc_{tag}_magnitude_summary.json",
              dict(bins=bins, identity_scope=scope, private_pairs=receipt["private_pairs"],
                   units="mas/yr; ground minus HLC; adjacent bins use the native external r magnitude"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all-owners", action="store_true")
    if not os.getenv("SLURM_JOB_ID"):
        parser.error("Use Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",parser.parse_args().all_owners)
