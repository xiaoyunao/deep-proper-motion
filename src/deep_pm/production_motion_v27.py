"""Recover membership of the already frozen bounded challenge for master reconciliation."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import argparse
import os

import numpy as np
import pandas as pd

from .__main__ import detection_arrays,tomllib
from .astrometry import unproject
from .boundary_increment_v26 import sky_owner
from .continuous_reference import verify_directory
from .coordinate_metric import fit_vector_motion,native_covariance,projected_covariance
from .full_coordinate_catalogue import member_key
from .incremental_catalogue_v26 import registry
from .io import digest,save_json
from .motion_rescue_v26 import generate
from .reference_visits_v26 import read
from .unified_selection_v27 import physical_row


def visit_key(survey,detection,exposure,detector):
    if survey=="SDSS":
        return ("SDSS",*physical_row(detection))
    if survey!="NSC":
        raise ValueError("Unknown bounded-track survey")
    return ("NSC",str(exposure),int(detector),detection.split("@",1)[0])


def matched_members(task):
    base,root,name,reg,cfg=task
    prior=base/"v2.6/private_motion/challenge-fields"/root.name/(name+".json")
    if not prior.exists():
        return [],"no_previously_audited_field"
    expected=read(prior)
    if not expected["result"]["tracks"]:
        return [],"no_archived_track"
    folder=root/name
    receipt=verify_directory(folder,("detections.csv","validation/gaia.csv"))
    if digest(receipt)!=expected["ticket"][0]:
        raise ValueError("Changed bounded challenge input")
    center=(reg["ra"],reg["dec"])
    d,xy,time,err=detection_arrays(folder,center,cfg)
    covariance=projected_covariance(d.ra_deg,d.dec_deg,center,native_covariance(err))
    selections,_=generate(xy,time,covariance,d.survey.to_numpy(),d.exposure_id.to_numpy())
    if len(selections)!=expected["result"]["tracks"]:
        raise ValueError("The previously recorded ground candidate count did not reproduce")
    entries,axes=registry(base/"v2.4/joint")
    rows=[]
    for members in selections:
        fit=fit_vector_motion(xy[members],time[members],covariance[members],2015.5)
        pos=unproject(fit.coeff[0],center)[0]
        owner=sky_owner(*pos,entries,axes)
        visits=d.iloc[members]
        ids=visits.detection_id.tolist()
        keys=[visit_key(x.survey,x.detection_id,x.exposure_id,x.detector_id) for x in visits.itertuples()]
        if len(set(keys))!=len(keys):
            raise ValueError("Repeated physical visit in a historical motion candidate")
        rows.append(dict(owner=owner,ids=ids,visits=keys,key=member_key(ids),parent=digest(prior)))
    return rows,"retrieved"


def check_owner(task):
    base,entry,rows=task
    source=Path(entry["source"])
    if digest(verify_directory(source,("detections.csv",)))!=entry["source_receipt_sha256"]:
        raise ValueError("Changed candidate production input")
    wanted={k for row in rows for k in row["visits"]}
    wanted_late={k[-1] for k in wanted if k[0]=="NSC"}
    got={}
    columns=["detection_id","survey","exposure_id","detector_id"]
    for block in pd.read_csv(source/"detections.csv",usecols=columns,chunksize=200000):
        eligible=block.survey.eq("SDSS")|block.detection_id.str.partition("@")[0].isin(wanted_late)
        for row in block.loc[eligible].itertuples():
            key=visit_key(row.survey,row.detection_id,row.exposure_id,row.detector_id)
            if key in wanted:
                if key in got and got[key]!=row.detection_id:
                    raise ValueError("Competing published identifiers for the same physical visit")
                got[key]=row.detection_id
    output=[]
    renamed=0
    missing=0
    for row in rows:
        if set(row["visits"])<=got.keys():
            ids=[got[k] for k in row["visits"]]
            renamed+=sum(a!=b for a,b in zip(ids,row["ids"]))
            output.append(dict(owner=row["owner"],ids=ids,key=member_key(ids),parent=row["parent"]))
        else:
            missing+=1
    return output,missing,renamed


def run(base,workers):
    stage=base/"v2.7/main-production/motion-physical"
    stage.mkdir(exist_ok=True,parents=True)
    output=stage/"private_candidates.parquet"
    seal=stage/"receipt.json"
    if seal.exists():
        if read(seal)["output"]!=digest(output):
            raise ValueError("Changed frozen bounded candidate ledger")
        return
    tasks=[]
    for root in sorted((base/"v0.2-challenge").glob("*/")):
        config=root/"challenge_regions.toml"
        if config.exists():
            cfg=tomllib.loads(config.read_text())
            tasks.extend((base,root,name,r,cfg) for name,r in cfg["regions"].items())
    if not tasks:
        raise ValueError("Missing archived bounded challenge definition")
    with ProcessPoolExecutor(max_workers=workers) as pool:
        parts=list(pool.map(matched_members,tasks,chunksize=1))
    all_rows=[r for p,_ in parts for r in p]
    order=Counter(state for _,state in parts)
    fits={}
    for row in all_rows:
        if row["owner"] is not None:
            fits.setdefault(row["owner"],{})[row["key"]]=row
    entries={e["core"]:e for e in registry(base/"v2.4/joint")[0]}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        accepted=list(pool.map(check_owner,[(base,entries[k],list(v.values())) for k,v in fits.items()]))
    rows=[r for f,_,_ in accepted for r in f]
    pd.DataFrame(rows,columns=["owner","ids","key","parent"]).to_parquet(output,index=False)
    save_json(seal,dict(output=digest(output),fields=dict(order),scope="Only frozen challenge tracks"))
    save_json(base/"v2.7/public/v27_production_motion_physical_summary.json",
              dict(cones=len(tasks),archived_tracks=len(all_rows),unique_ground_memberships=len(rows),
                   outside=sum(r["owner"] is None for r in all_rows),missing_detection=sum(n for _,n,_ in accepted),
                   alternate_native_label_joins=sum(n for _,_,n in accepted),fields=dict(order),
                   scope="Ground-only reconstruction of previously frozen candidates. SDSS joins use run, camcol, field and row; "
                         "NSC joins use exposure, detector and measurement serial. Membership precedes refitting and competition."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use NERSC Slurm")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers",type=int,default=12)
    a=p.parse_args()
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",a.workers)
