"""Recover actual TT times and observing conditions for the globally cleaned identities."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

from .continuous_reference import verify_directory
from .io import digest, save_json


def read(path):
    return json.loads(path.read_text())


@lru_cache(maxsize=1)
def checks(directory):
    marker = read(directory/"receipt.json")
    path = directory/"checksums.json"
    if digest(path) != marker["private_checksums"]:
        raise ValueError("Reference intake manifest changed")
    return read(path)


def one(task):
    work, entry = task
    intake = work/"reference-intake"
    name = entry["core"]
    inputs = checks(intake)
    files = sorted((intake/"cores"/("source_core="+name)).glob("*.parquet"))
    dest = work/"visits"
    dest.mkdir(exist_ok=True)
    receipt = dest/(name+".json")
    path = dest/(name+".parquet")
    signatures = [inputs[str(p.relative_to(intake))] for p in files]
    ticket = dict(source=entry["source_receipt_sha256"], reference=signatures, code=digest(Path(__file__)))
    if receipt.is_file():
        previous = read(receipt)
        if previous["ticket"]!=ticket or (previous["rows"] and digest(path)!=previous["sha256"]):
            raise RuntimeError("Changed completed visit partition")
        return previous["rows"]
    if not files:
        save_json(receipt,dict(rows=0,ticket=ticket))
        return 0
    if [digest(p) for p in files]!=signatures:
        raise ValueError("Changed global physical detections")
    ref=pd.concat([pd.read_parquet(p) for p in files],ignore_index=True)
    source=Path(entry["source"])
    if digest(verify_directory(source,("detections.csv","sdss.csv")))!=ticket["source"]:
        raise ValueError("Incompatible observing metadata")
    wanted=set(ref.detection_id)
    cols=["detection_id","exposure_id","survey","instrument","detector_id","band","observation_time",
          "time_scale","magnitude","magnitude_error","morphology","color","fwhm","airmass","field_id","x","y","nchild"]
    parts=[]
    for chunk in pd.read_csv(source/"detections.csv",usecols=lambda c:c in cols,chunksize=120000,low_memory=False):
        parts.append(chunk.loc[chunk.detection_id.isin(wanted)])
    obs=pd.concat(parts,ignore_index=True)
    if set(obs.detection_id)!=wanted or not obs.time_scale.eq("TT").all():
        raise ValueError("Missing held observations or incompatible time scale")
    hits=ref.merge(obs,on=["detection_id","exposure_id"],validate="one_to_one")
    if len(hits)!=len(ref) or not np.isfinite(hits.observation_time).all():
        raise ValueError("Failed measurement identity/time join")
    # SDSS publishes its r-band DCR calibration with r-i. Preserve this
    # independently of the normalized PSF g-i; treat invalid PSF flux as missing.
    early=hits.survey.eq("SDSS")
    hits["psf_ri"]=np.nan
    if early.any():
        phot=pd.read_csv(source/"sdss.csv",usecols=lambda s:s.lower() in ("objid","psfmag_r","psfmag_i"),
                         dtype=str)
        phot.columns=phot.columns.str.lower()
        phot["id"]="SDSS:"+phot.objid
        phot=phot.loc[phot.id.isin(wanted)]
        red=phot.psfmag_r.astype(float)
        ir=phot.psfmag_i.astype(float)
        phot["ri"]=(red-ir).where(red.between(10,35)&ir.between(10,35))
        distinct=phot[["id","ri"]].drop_duplicates()
        if distinct.id.duplicated().any():
            raise ValueError("Conflicting photometry for one physical measurement")
        hits.loc[early,"psf_ri"]=hits.loc[early,"detection_id"].map(distinct.set_index("id").ri)
    temp=path.with_suffix(".part")
    hits.to_parquet(temp,index=False,compression="zstd")
    temp.replace(path)
    save_json(receipt,dict(rows=len(hits),ticket=ticket,sha256=digest(path)))
    return len(hits)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("start",type=int)
    p.add_argument("stop",type=int)
    p.add_argument("workers",type=int)
    a=p.parse_args()
    if not os.getenv("SLURM_JOB_ID") or not 1<=a.workers<=int(os.environ["SLURM_CPUS_PER_TASK"]):
        p.error("Use allocated Slurm CPUs")
    base=Path(os.environ["PSCRATCH"])/"deep-proper-motion"
    work=base/"v2.6"
    plan=base/"v2.4/joint/registration/private_full_coordinate_plan.json"
    intake=read(work/"reference-intake/receipt.json")
    if digest(plan)!=intake["ticket"]["plan"]:
        raise ValueError("Changed registry")
    entries=read(plan)["cores"]
    if not 0 <= a.start < a.stop <= len(entries):
        p.error("Invalid core range")
    total=0
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        for n in pool.map(one,[(work,e) for e in entries[a.start:a.stop]]):
            total+=n
    save_json(work/f"public/v26_visits_{a.start}_{a.stop}_summary.json",
              dict(start=a.start,stop=a.stop,rows=total,job=os.environ["SLURM_JOB_ID"],
                   input=intake["private_checksums"]))


if __name__ == "__main__":
    main()
