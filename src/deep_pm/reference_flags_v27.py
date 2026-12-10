"""Sparse native bad-flag amendments to signed, full (unthinned) reference inputs."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import os

import duckdb
import numpy as np
import pandas as pd
from .continuous_reference import verify_directory
from .io import digest,save_json
from .reference_visits_v26 import read
from .unified_selection_v27 import sdss_rows


def extract(task):
    base,e,archive=task
    joint=base/"v2.4/joint"
    src=Path(e["source"])
    folder=base/"v2.7/reference-flags"
    name=e["core"]
    dest=folder/(name+".parquet")
    rec=dest.with_suffix(".json")
    old=joint/"input"/name/"reference.parquet"
    old_ticket=read(old.with_name("v22_reference_input_core_summary.json"))
    ticket=dict(c0=old_ticket["parquet_sha256"],source=e["source_receipt_sha256"],
                selection=digest(Path(__file__).with_name("unified_selection_v27.py")),
                extraction=digest(Path(__file__)))
    if rec.exists():
        result=read(rec)
        if result["ticket"]!=ticket or (result["rejected"] and digest(dest)!=result["amendment"]):
            raise ValueError("Native reference amendment changed")
        return result["rows"],result["rejected"]
    if digest(old)!=ticket["c0"]:
        raise ValueError("Original full reference changed")
    ref=pd.read_parquet(old,columns=["detection_id","reference","is_holdout","group"])
    early=ref.detection_id.str.startswith("SDSS:")
    bad=pd.Series(False,index=ref.index)
    if early.any():
        phot=sdss_rows(ref.loc[early,"detection_id"].drop_duplicates(),archive).reindex(ref.loc[early,"detection_id"])
        f1=phot["flags"].to_numpy(np.uint32)
        f2=phot["flags2"].to_numpy(np.uint32)
        bad.loc[early]=((f1&0x40004)!=0)|(((f1&0x1000)!=0)&((f2&0x1000)!=0))
    if (~early).any():
        if digest(verify_directory(src,("detections.csv",)))!=ticket["source"]:
            raise ValueError("Changed NSC measurement cache")
        wanted=set(ref.detection_id[~early])
        flags=[]
        for c in pd.read_csv(src/"detections.csv",usecols=["detection_id","quality_flags"],chunksize=200000):
            flags.append(c.loc[c.detection_id.isin(wanted)])
        data=pd.concat(flags).set_index("detection_id",verify_integrity=True)
        if set(data.index)!=wanted:
            raise ValueError("No measured flags for a reference identity")
        native=data.quality_flags.reindex(ref.loc[~early,"detection_id"]).to_numpy(float)
        if not (np.isfinite(native)&(native==np.floor(native))&(native>=0)&(native<=255)).all():
            raise ValueError("Unknown native NSC flags")
        bad.loc[~early]=(native.astype(int)&252)!=0
    keep=ref.loc[bad]
    if len(keep):
        tmp=dest.with_suffix(".part")
        keep.to_parquet(tmp,index=False,compression="zstd")
        tmp.replace(dest)
    save_json(rec,dict(ticket=ticket,rows=len(ref),rejected=len(keep),amendment=digest(dest) if len(keep) else None))
    return len(ref),len(keep)


def run(base,archive,start,stop,workers):
    joint=base/"v2.4/joint"
    w=base/"v2.7"
    entries=read(joint/"registration/private_full_coordinate_plan.json")["cores"]
    if start==stop==0:
        # One footprint-wide semi-join with the genuine peeled training graph.
        import json
        folder=w/"reference-flags"
        signatures={}
        for e in entries:
            mark=folder/(e["core"]+".json")
            rec=read(mark)
            if rec["rejected"]:
                data=mark.with_suffix(".parquet")
                if digest(data)!=rec["amendment"]:
                    raise ValueError("Changed or partial native amendment")
                signatures[e["core"]]=rec["amendment"]
        with duckdb.connect(str(joint/"graph/reference.duckdb"),read_only=True) as db:
            db.execute("SET threads=12")
            db.execute("SET memory_limit='60GB'")
            db.execute("CREATE TEMP TABLE excluded AS SELECT DISTINCT detection_id FROM read_parquet(?)",
                       [[str(folder/(k+".parquet")) for k in signatures]])
            summary=db.execute("""SELECT c.is_holdout,c.component,c.survey,count(*) AS visits,count(DISTINCT c.reference) AS refs,
                           count(DISTINCT c.grp) AS groups FROM (
                           SELECT t.reference,t.is_holdout,t."group" AS grp,m.component,split_part(t.detection_id,':',1) AS survey
                           FROM active t SEMI JOIN excluded x USING(detection_id)
                           LEFT JOIN read_parquet(?) m USING("group")
                           UNION ALL
                           SELECT t.reference,t.is_holdout,t."group",m.component,split_part(t.detection_id,':',1)
                           FROM clean t SEMI JOIN excluded x USING(detection_id) LEFT JOIN read_parquet(?) m USING("group")
                           WHERE t.is_holdout) c GROUP BY ALL""",[str(joint/"graph/private_group_components.parquet")]*2).fetchdf()
        save_json(w/"public/v27_full_reference_amendment_summary.json",dict(registered=len(entries),
            partitions_with_bad_flags=len(signatures),counts=json.loads(summary.to_json(orient="records"))))
        return
    if not 0<=start<stop<=len(entries):
        raise ValueError("Invalid registry partition")
    (w/"reference-flags").mkdir(exist_ok=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        results=list(pool.map(extract,[(base,e,archive) for e in entries[start:stop]],chunksize=1))
    save_json(w/f"public/v27_native_flags_{start}_{stop}_summary.json",dict(start=start,stop=stop,
        source_occurrences=sum(x for x,y in results),flagged_occurrences=sum(y for x,y in results)))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    p=argparse.ArgumentParser()
    p.add_argument("archive",type=Path)
    p.add_argument("start",type=int)
    p.add_argument("stop",type=int)
    p.add_argument("workers",type=int)
    a=p.parse_args()
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",a.archive,a.start,a.stop,a.workers)
