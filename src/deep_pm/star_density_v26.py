"""Publish binned PM comparisons and opportunity denominators from private stellar pairs."""
import os
from pathlib import Path

import numpy as np
import pandas as pd

from .io import digest, save_json
from .reference_visits_v26 import read

EDGES = np.linspace(-40., 40., 81)
MAG = [19., 20., 21., 22., 22.5, 23.]


def joint(frame, magnitude, ours, external):
    mag = frame[magnitude].to_numpy(float)
    xy = frame[list(ours)].to_numpy(float)
    ref = frame[list(external)].to_numpy(float)
    good = np.isfinite(xy).all(axis=1) & np.isfinite(ref).all(axis=1) & np.isfinite(mag)
    hist = []
    residual_hist = []
    trends = []
    selection = good & (mag >= 21.) & (mag < 23.)
    for k in range(2):
        x=xy[selection,k]
        y=ref[selection,k]
        counts = np.histogram2d(x,y,bins=(EDGES,EDGES))[0]
        delta=x-y
        residual_hist.append(np.histogram2d(x,delta,bins=(EDGES,EDGES))[0].astype(int))
        axis_trend=[]
        for lo in np.arange(-40,40,5):
            use=(x>=lo)&(x<lo+5)
            if use.sum()>=30:
                med=np.median(delta[use])
                axis_trend.append([float(np.median(x[use])),float(med),
                                   float(1.4826*np.median(abs(delta[use]-med))),int(use.sum())])
        trends.append(axis_trend)
        hist.append(counts.astype(int))
    bins = []
    for lo, hi in zip(MAG[:-1], MAG[1:]):
        take = good & (mag >= lo) & (mag < hi)
        if not take.any():
            bins.append(dict(lo=lo, hi=hi, n=0))
            continue
        delta = xy[take] - ref[take]
        med = np.median(delta, axis=0)
        radii = np.linalg.norm(delta, axis=1)
        bins.append(dict(lo=lo, hi=hi, n=int(take.sum()), median=med,
                         nmad=1.4826*np.median(abs(delta-med),axis=0), p68=np.quantile(radii,.68),
                         above20=int((radii>20.).sum())))
    return dict(total=int(good.sum()), dark=int(selection.sum()),
                in_plot=[int(h.sum()) for h in hist], counts=hist, residual_counts=residual_hist, trends=trends, bins=bins)


def run(base, dataset, all_owners=False):
    if all_owners and dataset != "s82":
        raise ValueError("Global competitive ground matches are available for the S82 comparison")
    work = base/"v2.6"
    if dataset == "gps1":
        receipt = work/"public/v26_gps1_verified_summary.json"
        match = work/"private_gps1_verified/matches.parquet"
        verify = read(receipt)
        stars = pd.read_parquet(match)
        if len(stars) != verify["unique_matches"] or stars.objID.duplicated().any() or stars.src.duplicated().any():
            raise ValueError("GPS1+ identities disagree")
        valid = stars.e_pmxRA.gt(0) & stars.e_pmxDE.gt(0)
        output = {"blind_common": joint(stars[valid], "rmag", ("pm_e","pm_n"), ("pmxRA","pmxDE"))}
    else:
        tag = "all_owners" if all_owners else "final"
        scope = "all-owners" if all_owners else "s82"
        receipt = work/"public"/f"v26_stripe82_{tag}_summary.json"
        match = work/"closure"/scope/"private_hlc_increment.parquet"
        if digest(match) != read(receipt)["private_pairs"]:
            raise ValueError("HLC pairs changed")
        stars = pd.read_parquet(match)
        if stars.identity.duplicated().any():
            raise ValueError("Nonunique HLC denominator")
        ordinary = stars.ours_e.notna() & stars.ours_n.notna()
        extra = stars.long_joint.fillna(False)
        extra &= stars["mode"].ne("frozen_m0") if all_owners else ~ordinary
        output = {"original":joint(stars[ordinary], "r", ("ours_e","ours_n"), ("pm_e","pm_n")),
                  "new_long":joint(stars[extra], "r", ("inc_e","inc_n"), ("pm_e","pm_n"))}
    label = dataset + "_all_owners" if all_owners else dataset
    save_json(work/f"public/v26_{label}_paper_density_summary.json",
              dict(receipt=digest(receipt), pair_sha256=digest(match), edges=EDGES,
                   magnitude_range_for_density=[21.,23.], axes="This work on x; external PM or this work minus external on y", populations=output,
                   unit="mas/yr; away from the plotted axes all valid pairs remain in the magnitude statistics"))


if __name__ == "__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", choices=["gps1","s82"])
    parser.add_argument("--all-owners", action="store_true")
    args=parser.parse_args()
    if not os.getenv("SLURM_JOB_ID"):
        parser.error("Use Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",args.dataset, args.all_owners)
