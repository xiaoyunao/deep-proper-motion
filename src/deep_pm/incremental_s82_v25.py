"""Compare newly fitted pilot candidates to the frozen S82 HLC control."""
import argparse
import json
import os
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from .exposure_catalogues import coordinates, inside
from .io import digest, save_json
from .paper_readout_v25 import BASELINE, CLOSURE, verified
from .stream_json import array_items
from .stripe82_comparison_v24 import pair, stats, binomial


def validate(root, cache, output, entries, audit=False):
    private=root/"assessment/s82/private_pairs.parquet"
    proof=verified(private,private.with_name("v24_stripe82_comparison_summary.json"),"pair_sha256")
    targets=pd.read_parquet(private,columns=["identity","r","ra","dec","ours_e","ours_n","pm_e","pm_n","in_nominal","time_opportunity"])
    nearby=[]
    records=[]
    claimed=set()
    with duckdb.connect(str(root/"catalogue/catalogue.duckdb"),read_only=True) as db:
        db.execute("set threads=4")
        for entry in entries:
            spec=entry["spec"]
            possible=inside(targets.ra,targets.dec,spec,.003)
            here=targets.loc[possible].copy()
            here["eligible"]=inside(here.ra,here.dec,spec)&here.in_nominal&here.time_opportunity
            nearby.append(here)
            label=entry["core"]
            file=cache/"private_incremental"/(label+".json.gz")
            if digest(file)!=json.loads(file.with_name(label+".json").read_text())["sha256"]:
                raise ValueError("Changed incremental fit rows")
            data=db.execute("""SELECT ra_deg,dec_deg FROM accepted
                         WHERE abs(((ra_deg-?+540)%360)-180)<? AND dec_deg BETWEEN ? AND ?""",
                           [np.mean(spec["ra"]),np.ptp(spec["ra"])/2+.003,spec["dec"][0]-.003,spec["dec"][1]+.003]).fetchall()
            frozen=cKDTree(coordinates(*np.asarray(data).T)) if data else None
            for row in array_items(file):
                if row["status"]!="finite_candidate":
                    continue
                ra,dec=row["position_deg"]
                ids=set(row["detection_ids"])
                if len(ids)!=len(row["detection_ids"]) or ids&claimed:
                    raise ValueError("Repeated new physical member within fixed S82 subset")
                claimed.update(ids)
                # Private candidates close to an existing recommended identity
                # remain positional conflicts even if the member IDs differ.
                close=frozen is not None and frozen.query(coordinates([ra],[dec]))[0][0]<2*np.sin(np.deg2rad(.7/3600)/2)
                record = dict(ra=ra, dec=dec, inc_e=row["pm_icrs_masyr"][0], inc_n=row["pm_icrs_masyr"][1],
                              valid=not close, mode=row["pm_solution_mode"])
                if audit:
                    flags = set(row["quality_flags"])
                    record["usable_long_joint"] = (row["pm_solution_mode"] == "joint_multi_epoch"
                        and row["time_baseline_yr"] >= 5
                        and not flags.intersection(["large_formal_error", "large_residual", "single_tt_day"]))
                    record["formal_large"] = "large_formal_error" in flags
                    record["residual_large"] = "large_residual" in flags
                records.append(record)
    stars=pd.concat(nearby,ignore_index=True).sort_values("eligible",ascending=False).drop_duplicates("identity").reset_index(drop=True)
    columns = ["ra", "dec", "valid", "inc_e", "inc_n", "mode"]
    if audit:
        columns.extend(["usable_long_joint", "formal_large", "residual_large"])
    candidates = pd.DataFrame(records, columns=columns)
    i,j=pair(stars,candidates)
    matched=stars.iloc[i].reset_index(drop=True)
    matched[["inc_e", "inc_n"]] = candidates.iloc[j][["inc_e", "inc_n"]].to_numpy(dtype=float)
    matched["mode"] = candidates.iloc[j]["mode"].to_numpy()
    if audit:
        for flag in ("usable_long_joint", "formal_large", "residual_large"):
            matched[flag] = candidates.iloc[j][flag].to_numpy(dtype=bool)
        matched = matched.merge(exit_evidence(output, entries, proof["pair_sha256"]), on="identity",
                                how="left", validate="one_to_one")
    shifted=candidates.copy()
    shifted["ra"]=(shifted.ra+7./3600)%360
    negative,_=pair(stars,shifted)
    counts={}
    for lo,hi in ((21,22),(22,22.5),(22.5,23)):
        parent=stars.loc[stars.eligible&stars.r.ge(lo)&stars.r.lt(hi)]
        new=matched.loc[matched.eligible&matched.ours_e.isna()&matched.r.ge(lo)&matched.r.lt(hi)]
        before=int(parent.ours_e.notna().sum())
        n=len(parent)
        controls=stars.iloc[negative]
        false=int((controls.eligible & controls.ours_e.isna() & controls.r.ge(lo)&controls.r.lt(hi)).sum())
        counts[f"{lo:g}-{hi:g}"]=dict(parent=n,recovered_original=binomial(before,n),
            new_match=len(new),expanded=binomial(before+len(new),n),shifted_negative_pairs=false,
            only_new_delta_to_hlc=stats(new,"inc"),modes=new["mode"].value_counts().to_dict())
        if audit:
            stable = new.loc[new.usable_long_joint]
            counts[f"{lo:g}-{hi:g}"]["audit"] = dict(
                exit_evidence=new.status.fillna("not_in_signed_exit_cohort").value_counts().to_dict(),
                long_joint_quality_matches=len(stable), long_joint_delta_to_hlc=stats(stable, "inc"),
                expanded_long_joint=binomial(before+len(stable),n),
                new_large_formal=int(new.formal_large.sum()), new_large_residual=int(new.residual_large.sum()),
                baseline_existing_delta_to_hlc=stats(parent.loc[parent.ours_e.notna()], "ours"))
    if audit:
        upstream = json.loads((output/"public/v25_incremental_s82_validation_summary.json").read_text())
        if (upstream["pair_sha256"] != proof["pair_sha256"] or upstream["candidate_solutions"] != len(candidates)
                or any({k:v for k,v in val.items() if k != "audit"} != upstream["by_r"][mag]
                       for mag,val in counts.items())):
            raise ValueError("Cached audit changed the frozen Stripe 82 comparison")
    name = "v25_incremental_s82_audit_summary.json" if audit else "v25_incremental_s82_validation_summary.json"
    save_json(output/"public"/name,dict(baseline=BASELINE,closure_sha256=CLOSURE,
        pair_sha256=proof["pair_sha256"],cores=len(entries),candidate_solutions=len(candidates),
        identity_conflicts=int((~candidates.valid.astype(bool)).sum()),by_r=counts,slurm_job=os.environ["SLURM_JOB_ID"],
        scope="New finite solutions selected in eight metadata-only S82 cores before comparison. Reciprocal 0.7 arcsec with 0.3 arcsec competition margin, same fixed HLC parent and 7 arcsec positional negative control. Baseline-neighbor conflicts rejected. No global identity closure." ))



def exit_evidence(work, entries, signature):
    frames = []
    for entry in entries:
        path = work/"private_s82_exit"/(entry["core"]+".parquet")
        if not path.is_file():
            continue
        proof = json.loads(path.with_suffix(".json").read_text())
        source = proof["binding"]
        if (source["closure"] != CLOSURE or source["pairs"] != signature
                or source["source"] != entry["source_receipt_sha256"] or digest(path) != proof["sha256"]):
            raise ValueError("Changed signed HLC exit evidence")
        frames.append(pd.read_parquet(path, columns=["identity", "status"]))
    if not frames:
        raise ValueError("No signed HLC exit shards for the S82 pilot")
    result = pd.concat(frames, ignore_index=True)
    if result.identity.duplicated().any():
        raise ValueError("Repeated HLC diagnostic identity")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("work", type=Path)
    a = parser.parse_args()
    if not os.getenv("SLURM_JOB_ID"):
        parser.error("Use a Slurm allocation")
    root = a.base/"joint"
    if digest(root/"catalogue/v22_catalogue_ownership_summary.json") != CLOSURE:
        raise ValueError("Changed source closure")
    plan = root/"registration/private_full_coordinate_plan.json"
    if digest(plan) != json.loads((root/"catalogue/private_closure_binding.json").read_text())["plan_sha256"]:
        raise ValueError("Changed registered footprint")
    cache = a.work/"stripe82-pilot"
    labels = {p.stem for p in (cache/"private_incremental").glob("*.json")}
    entries = [e for e in json.loads(plan.read_text())["cores"] if e["core"] in labels]
    if len(entries) != 8 or len(labels) != 8:
        raise ValueError("Changed registered eight-core audit")
    validate(root, cache, a.work, entries, audit=True)
