"""Checkpoint exact native metadata for the physically selected motion members."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from io import BufferedReader
import os
from pathlib import Path

import duckdb
import pandas as pd

from .io import digest,read_summary,save_json
from .production_motion_v27 import visit_key
from .unified_trial_v27 import CheckedInput


@lru_cache(maxsize=1)
def registry(base):
    return {e["core"]:e for e in read_summary(base/"v2.4/joint/registration/private_full_coordinate_plan.json")["cores"]}


def extract(args):
    base, origin, ids, binding=args
    root=base/"v2.8/adoption/native"
    receipt=root/(origin+".json")
    target=receipt.with_suffix(".parquet")
    entry=registry(base)[origin]
    sig=[binding,entry["source_receipt_sha256"]]
    if receipt.exists():
        r=read_summary(receipt)
        if r["inputs"]!=sig or digest(target)!=r["sha"]:
            raise ValueError("Different native closure inputs")
        return r["rows"]
    src=Path(entry["source"])
    mark=src/"run_manifest.json"
    if digest(mark)!=sig[1]:
        raise ValueError("Different original detection receipt")
    sha={k:v for steps in read_summary(mark)["stages"].values() if steps[-1]["state"]=="completed"
         for k,v in steps[-1]["outputs"].items()}["detections.csv"]
    cols=["detection_id","survey","exposure_id","detector_id","ra_deg","dec_deg","observation_time",
          "time_scale","morphology","band","instrument","sigma_east_mas","sigma_north_mas","quality_flags","magnitude","magnitude_error"]
    raw=CheckedInput(src/"detections.csv")
    wanted=set(ids)
    with BufferedReader(raw,buffer_size=1048576) as stream:
        chunks=[f.loc[f.detection_id.isin(wanted)].copy() for f in pd.read_csv(stream,usecols=cols,
            dtype=dict(detection_id=str,exposure_id=str,detector_id=str,quality_flags=str),chunksize=160000,low_memory=False)]
    if raw.hash.hexdigest()!=sha:
        raise ValueError("Native detection bytes changed")
    f=pd.concat(chunks,ignore_index=True)
    if set(f.detection_id)!=wanted or f.detection_id.duplicated().any():
        raise ValueError("Unresolved native visit")
    for col in ("morphology","ra_deg","dec_deg","observation_time","sigma_east_mas","sigma_north_mas","magnitude","magnitude_error"):
        f[col]=pd.to_numeric(f[col],errors="raise").astype(float)
    for col in ("instrument","time_scale","band","exposure_id","detector_id","quality_flags"):
        f[col]=f[col].astype("string")
    f["native_label"]=["|".join(str(i) for i in visit_key(*r)) for r in f[["survey","detection_id","exposure_id","detector_id"]].itertuples(index=False,name=None)]
    f["origin"]=origin
    temp=target.with_suffix(".partial")
    f.to_parquet(temp,index=False,compression="zstd")
    temp.replace(target)
    save_json(receipt,dict(inputs=sig,sha=digest(target),rows=len(f)))
    return len(f)


def run(b,part,parts,workers):
    w=b/"v2.8/adoption"
    root=w/"native"
    root.mkdir(exist_ok=True)
    src=w/"amendments.duckdb"
    probe=digest(src)
    binding=[probe,digest(w/"private_inputs.json"),digest(Path(__file__))]
    with duckdb.connect(str(src),read_only=True) as db:
        f=db.execute("SELECT DISTINCT origin,id FROM member_origins WHERE hash(origin)%?=? ORDER BY origin,id",[parts,part]).fetchdf()
    tasks=[(b,k,g.id.tolist(),binding) for k,g in f.groupby("origin",sort=False)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i,n in enumerate(pool.map(extract,tasks,chunksize=1)):
            if i%250==0: print("Signed native origin",i,"of",len(tasks),flush=True)
    if probe!=digest(src):
        raise ValueError("Selection changed while checking native inputs")
    save_json(w/(f"native_part_{part}_{parts}.json"),dict(binding=binding,origins=len(tasks),rows=len(f)))


if __name__=="__main__":
    if not os.environ.get("SLURM_JOB_ID"):raise SystemExit("Use Slurm")
    p=ArgumentParser()
    p.add_argument("--part",type=int,required=True)
    p.add_argument("--parts",type=int,default=4)
    p.add_argument("--workers",type=int,default=40)
    a=p.parse_args()
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",a.part,a.parts,a.workers)
