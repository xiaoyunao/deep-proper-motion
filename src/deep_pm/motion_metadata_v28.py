"""Audit overlapping visits and recover morphology for adopted motion amendments."""
from concurrent.futures import ThreadPoolExecutor
from io import BufferedReader
from pathlib import Path
import os
import numpy as np
import pandas as pd
from .io import digest,read_summary
from .production_motion_v27 import visit_key
from .unified_trial_v27 import CheckedInput


def read_visits(task):
    entry, wanted=task
    p=Path(entry["source"])
    ticket=p/"run_manifest.json"
    if digest(ticket)!=entry["source_receipt_sha256"]:
        raise ValueError("Changed origin during metadata closure")
    outputs={k:v for versions in read_summary(ticket)["stages"].values() if versions[-1]["state"]=="completed"
             for k,v in versions[-1]["outputs"].items()}
    columns=["detection_id","survey","exposure_id","detector_id","observation_time","time_scale",
             "ra_deg","dec_deg","morphology"]
    raw=CheckedInput(p/"detections.csv")
    with BufferedReader(raw,buffer_size=1024**2) as stream:
        found=[g.loc[g.detection_id.isin(wanted)].copy() for g in pd.read_csv(stream,usecols=columns,
            chunksize=160000,dtype={"detector_id":str,"exposure_id":str},low_memory=False)]
    if raw.hash.hexdigest()!=outputs["detections.csv"]:
        raise ValueError("Signed physical measurement input differs")
    found=pd.concat(found,ignore_index=True)
    if found.detection_id.duplicated().any() or set(found.detection_id)!=wanted:
        raise ValueError("Ambiguous native measurement at metadata closure")
    return found


def complete(db,b,selected):
    if not selected: return
    registry={e["core"]:e for e in read_summary(b/"v2.4/joint/registration/private_full_coordinate_plan.json")["cores"]}
    src=db.sql("SELECT id,origin FROM member_origins").fetchdf()
    if set(src.id)!={x for r in selected for x in r["ids"]}:
        raise ValueError("There are adopted visits without an acquisition origin")
    jobs=[(registry[k],set(v.id)) for k,v in src.groupby("origin")]
    with ThreadPoolExecutor(max_workers=16) as pool:
        all_visits=pd.concat(pool.map(read_visits,jobs),ignore_index=True).drop_duplicates()
    if all_visits.detection_id.duplicated().any():
        raise ValueError("Different epoch/coordinates for the same accepted visit")
    physical=[visit_key(r.survey,r.detection_id,r.exposure_id,r.detector_id) for r in all_visits.itertuples()]
    if len(set(physical))!=len(physical):
        raise ValueError("Alternate native labels compete for one physical measurement")
    tab=all_visits.set_index("detection_id")
    for r in selected:
        f=tab.loc[r["ids"]]
        shapes=f.loc[f.survey.eq("NSC"),"morphology"]
        shapes=shapes.loc[shapes.between(0,1)]
        r["median_nsc_class_star"]=float(shapes.median()) if len(shapes) else None
        r["sdss_native_types"]=sorted(set(f.loc[f.survey.eq("SDSS"),"morphology"].dropna().astype(int)))

