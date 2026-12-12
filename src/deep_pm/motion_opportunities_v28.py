"""Freeze all retrieved bright Gaia DR3 motion opportunities, including zero ground hits."""
from concurrent.futures import ProcessPoolExecutor
import os
from pathlib import Path
import numpy as np
import pandas as pd
from .exposure_catalogues import inside
from .io import digest,read_summary,save_json
from .search_motion_v28 import gaia_seeds


def one(e):
    src=Path(e["source"])
    p=src/"run_manifest.json"
    if digest(p)!=e["source_receipt_sha256"]:
        raise ValueError("Changed acquisition")
    outputs={k:v for history in read_summary(p)["stages"].values() if history[-1]["state"]=="completed" for k,v in history[-1]["outputs"].items()}
    g=gaia_seeds(src,outputs)
    names=["physical_id","ra_deg","dec_deg","reference_epoch","pm_e","pm_n","mode","phot_g_mean_mag"]
    if g is None: return None
    f=g.loc[inside(g.ra_deg,g.dec_deg,e["spec"]),names].copy()
    f["origin"]=e["core"]
    return f


if __name__=="__main__":
    if not os.environ.get("SLURM_JOB_ID"): raise SystemExit("Use NERSC Slurm")
    b=Path(os.environ["PSCRATCH"])/"deep-proper-motion"
    w=b/"v2.8/gaia-opportunity"
    w.mkdir(exist_ok=True)
    plan=b/"v2.4/joint/registration/private_full_coordinate_plan.json"
    entries=read_summary(plan)["cores"]
    covered=0
    with ProcessPoolExecutor(max_workers=36) as pool:
        for i in range(0,len(entries),256):
            out=w/("%05d.parquet"%i)
            receipt=out.with_suffix(".json")
            sig=[e["source_receipt_sha256"] for e in entries[i:i+256]]
            if receipt.exists():
                r=read_summary(receipt)
                if r["inputs"]!=sig or digest(out)!=r["sha"]: raise ValueError("Wrong registered control partition")
                covered+=r["available"]
                continue
            pieces=[f for f in pool.map(one,entries[i:i+256],chunksize=4) if f is not None]
            covered+=len(pieces)
            f=pd.concat(pieces,ignore_index=True) if pieces else pd.DataFrame(columns=["physical_id"])
            f.to_parquet(out,index=False,compression="zstd")
            save_json(receipt,dict(inputs=sig,sha=digest(out),available=len(pieces),rows=len(f)))
    parts=[pd.read_parquet(p) for p in sorted(w.glob("[0-9]*.parquet"))]
    f=pd.concat(parts,ignore_index=True)
    if len(f):
        repeat=f.loc[f.physical_id.duplicated(False)]
        if len(repeat) and repeat.groupby("physical_id")[["pm_e","pm_n","reference_epoch"]].nunique().max().max()>1:
            raise ValueError("Inconsistent DR3 records")
        f=f.drop_duplicates("physical_id")
        f["speed"]=np.hypot(f.pm_e,f.pm_n)
    out=w/"private_opportunities.parquet"
    f.to_parquet(out,index=False,compression="zstd")
    save_json(w/"summary.json",dict(registered=len(entries),cache_available=covered,unique=len(f),
          routes=f["mode"].value_counts().to_dict() if len(f) else {},sha=digest(out),registry=digest(plan),
          scope="G<20, RUWE<1.4, both PM errors <2 mas/yr and 50–2000 mas/yr in available Gaia DR3 caches, at reference coordinates within registered acquisition boxes. Ground detection and multi-year opportunities are narrower and evaluated separately."))

