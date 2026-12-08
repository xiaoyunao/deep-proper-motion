"""Compare newly fitted pilot candidates to the frozen S82 HLC control."""
import json
import os

import duckdb
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from .exposure_catalogues import coordinates, inside
from .io import digest, save_json
from .paper_readout_v25 import BASELINE, CLOSURE, verified
from .stream_json import array_items
from .stripe82_comparison_v24 import pair, stats, binomial


def validate(root, cache, output, entries):
    private=root/"assessment/s82/private_pairs.parquet"
    proof=verified(private,private.with_name("v24_stripe82_comparison_summary.json"),"pair_sha256")
    targets=pd.read_parquet(private,columns=["identity","r","ra","dec","ours_e","pm_e","pm_n","in_nominal","time_opportunity"])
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
                records.append(dict(ra=ra,dec=dec,inc_e=row["pm_icrs_masyr"][0],inc_n=row["pm_icrs_masyr"][1],
                                    valid=not close,mode=row["pm_solution_mode"]))
    stars=pd.concat(nearby,ignore_index=True).sort_values("eligible",ascending=False).drop_duplicates("identity").reset_index(drop=True)
    candidates=pd.DataFrame(records,columns=["ra","dec","valid","inc_e","inc_n","mode"])
    i,j=pair(stars,candidates)
    matched=stars.iloc[i].reset_index(drop=True)
    matched[["inc_e", "inc_n"]] = candidates.iloc[j][["inc_e", "inc_n"]].to_numpy(dtype=float)
    matched["mode"] = candidates.iloc[j]["mode"].to_numpy()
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
    save_json(output/"public/v25_incremental_s82_validation_summary.json",dict(baseline=BASELINE,closure_sha256=CLOSURE,
        pair_sha256=proof["pair_sha256"],cores=len(entries),candidate_solutions=len(candidates),
        identity_conflicts=int((~candidates.valid.astype(bool)).sum()),by_r=counts,slurm_job=os.environ["SLURM_JOB_ID"],
        scope="New finite solutions selected in eight metadata-only S82 cores before comparison. Reciprocal 0.7 arcsec with 0.3 arcsec competition margin, same fixed HLC parent and 7 arcsec positional negative control. Baseline-neighbor conflicts rejected. No global identity closure." ))
