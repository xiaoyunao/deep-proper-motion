"""Measure the change in target eligibility against the immutable survey cache."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import os
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd
from .allband_qso import physical_candidates
from .color_trial_v26 import registration
from .continuous_reference import verify_directory
from .io import digest,save_json
from .reference_visits_v26 import read
from .unified_selection_v27 import locus, observing_night, sdss_rows, target_mask


def order(name):
    return sha256(("v27-holdout:"+name).encode()).digest()


def one(task):
    base,entry,archive=task
    start=monotonic()
    source=Path(entry["source"])
    if digest(verify_directory(source,("detections.csv",)))!=entry["source_receipt_sha256"]:
        raise ValueError("Input receipt changed")
    d=pd.read_csv(source/"detections.csv",low_memory=False)
    e=sdss_rows(d.loc[d.survey.eq("SDSS"),"detection_id"],archive)
    new=target_mask(d,e)
    old=physical_candidates(d)
    counts=dict(rows=len(d),old=int(old.sum()),wide=int(new.sum()),added=int((new&~old).sum()),
                dropped=int((old&~new).sum()),missing_sigma=int(d[["sigma_east_mas","sigma_north_mas"]].isna().any(axis=1).sum()))
    ref=base/"v2.4/joint/input"/entry["core"]/"reference.parquet"
    r=pd.read_parquet(ref,columns=["detection_id","reference","is_holdout"])
    j=r.merge(d[["detection_id","survey","quality_flags"]].assign(accept=new),on="detection_id",validate="many_to_one")
    if len(j)!=len(r):raise ValueError("Missing original reference detection")
    counts.update(reference_rows=len(r),reference_bad=int((~j.accept).sum()),ref_nsc_bad=int((~j.accept&j.survey.eq("NSC")).sum()))
    ids=j.loc[j.survey.eq("SDSS"),"detection_id"].unique()
    if len(ids):
        l=locus(e.loc[ids])
        counts.update(ref_sdss=len(l),color_domain=int(l.locus_domain.sum()),compatible=int(l.locus_compatible.sum()))
    supported=d[new]
    counts["unique_night_or_run"]=int(observing_night(supported).nunique())
    return dict(counts=counts,seconds=monotonic()-start,input_bytes=(source/"detections.csv").stat().st_size)


def run(base,archive):
    reg=read(base/"v2.4/joint/registration/private_full_coordinate_plan.json")
    sample=sorted(registration(reg["cores"]),key=lambda e:order(e["core"]))[:16]
    with ProcessPoolExecutor(max_workers=8) as pool:
        result=list(pool.map(one,[(base,e,archive) for e in sample]))
    counts=Counter()
    for r in result:counts.update(r["counts"])
    save_json(base/"v2.7/public/v27_selection_pilot_summary.json",
              dict(origins=len(result),counts=counts,worker_seconds=sum(r["seconds"] for r in result),
                   input_bytes=sum(r["input_bytes"] for r in result),
                   registration=sha256("|".join(e["source_receipt_sha256"] for e in sample).encode()).hexdigest(),
                   unit="Detection occurrences within registered origins, before cross-origin deduplication."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):raise SystemExit("Use Slurm")
    parser=argparse.ArgumentParser()
    parser.add_argument("archive",type=Path)
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",parser.parse_args().archive)
