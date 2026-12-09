"""Produce missing finite PM estimates with field-native flags and exclusive v2.4 claims."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from .allband_qso import physical_candidates
from .continuous_reference import verify_directory
from .full_coordinate_catalogue import member_key
from .full_coordinate_sources import component_map
from .incremental_motion_v25 import component_candidates, prior_claims
from .io import digest, save_json
from .paper_readout_v25 import CLOSURE
from .precision_v03 import calibration_groups
from .stream_json import array_items

FIELDS=pa.schema([
    ("member_key",pa.string()),("ids",pa.list_(pa.string())),("status",pa.string()),("mode",pa.string()),
    ("solution_provenance",pa.string()),("component",pa.int32()),("graph",pa.string()),
    ("ra",pa.float64()),("dec",pa.float64()),("pm_e",pa.float64()),("pm_n",pa.float64()),
    ("se_e",pa.float64()),("se_n",pa.float64()),("covariance",pa.list_(pa.float64())),
    ("epoch",pa.float64()),("span",pa.float64()),("supported",pa.int32()),("tt_days",pa.int32()),
    ("dof",pa.int32()),("residual",pa.float64()),("flags",pa.list_(pa.string())),
    ("nsc_shape",pa.string()),("unknown_fraction",pa.float64()),("sdss_types",pa.string()),
    ("groups",pa.list_(pa.string())),("weights",pa.list_(pa.float64()))])


@lru_cache(maxsize=1)
def registry(root):
    plan=root/"registration/private_full_coordinate_plan.json"
    entries=json.loads(plan.read_text())["cores"]
    axes=np.array([[*e["spec"]["ra"],*e["spec"]["dec"]] for e in entries])
    return entries,axes


def adjacent(entries, axes, index):
    west,east,south,north=axes[index]
    delta=abs(((axes[:,0]+axes[:,1]-west-east)/2+180)%360-180)
    hit=(delta<=(east-west+axes[:,1]-axes[:,0])/2+.3)&(axes[:,2]<=north+.3)&(axes[:,3]>=south-.3)
    return [entries[k]["core"] for k in np.flatnonzero(hit)]


def flatten(row,comp):
    cov=row.get("covariance")
    e,n=[None,None] if cov is None else row["pm_icrs_masyr"]
    se,sn=row.get("pm_error_masyr",[None,None])
    shape=row["nsc_class_star"]
    return dict(member_key=member_key(row["detection_ids"]),ids=row["detection_ids"],
        status=row["status"],mode=row["pm_solution_mode"],solution_provenance="ground_M0" if cov is not None else None,
        component=comp,graph=row["component"],ra=row["position_deg"][0],dec=row["position_deg"][1],
        pm_e=e,pm_n=n,se_e=se,se_n=sn,covariance=np.ravel(cov).tolist() if cov is not None else None,
        epoch=row["reference_epoch"],span=row.get("time_baseline_yr"),supported=row["astrometric_support"],
        tt_days=row.get("independent_tt_days"),dof=row.get("residual_dof"),residual=row.get("normalized_residual_p68"),
        flags=row["quality_flags"],nsc_shape=shape["state"],unknown_fraction=shape["unknown_fraction"],
        sdss_types=json.dumps(row["sdss_type_counts"],sort_keys=True),groups=row.get("physical_groups"),
        weights=row.get("robust_weight"))


def one(task, *, dispatch=None, output=None):
    base,i=task
    root=base/"v2.4/joint"
    entries,axes=registry(root)
    entry=entries[i];label=entry["core"]
    source=Path(entry["source"])
    folder=base/"v2.6/incremental" if output is None else output
    folder.mkdir(exist_ok=True)
    out=folder/(label+".parquet")
    marker=out.with_suffix(".json")
    code=Path(__file__)
    ticket=dict(input=entry["source_receipt_sha256"],closure=CLOSURE,implementation=digest(code),
        candidate=digest(code.with_name("incremental_motion_v25.py")),labels=digest(code.with_name("selection_semantics.py")))
    if marker.exists():
        rec=json.loads(marker.read_text())
        legacy = dict(ticket, implementation="c5f28b85026eec19a0c6311bc2e29a176879b6cc87efad2f596920a15f6606a4",
                      candidate="df03e733e56704c1f4bff846974e1d2617eddd3a48d0122c62cec96abdab2d38")
        if rec["ticket"] not in (ticket,legacy) or rec["sha256"]!=digest(out):
            raise ValueError("Incompatible incremental checkpoint")
        return rec
    if digest(verify_directory(source,("detections.csv",)))!=ticket["input"]:
        raise ValueError("Changed normalized input")
    df=pd.read_csv(source/"detections.csv",low_memory=False)
    if df.detection_id.duplicated().any():
        raise ValueError("Duplicate physical detection")
    df=df.loc[physical_candidates(df)].reset_index(drop=True)
    df["group"]=calibration_groups(df)
    mapping,_=component_map(str(root))
    comp=mapping.reindex(df["group"]).fillna(-1).to_numpy(int)
    claims=df.detection_id.isin(prior_claims(root,adjacent(entries,axes,i))).to_numpy()
    cached={}
    for old in [base/"v2.5/private_incremental",base/"v2.5/stripe82-pilot/private_incremental"]:
        proof=old/(label+".json")
        if proof.exists():
            prior=json.loads(proof.read_text())
            path=old/(label+".json.gz")
            if prior["ticket"]["source"]!=ticket["input"] or prior["ticket"]["closure"]!=CLOSURE or prior["sha256"]!=digest(path):
                raise ValueError("Changed prior candidate cache")
            cached.update({r["candidate_member_sha256"]:r for r in array_items(path) if r["status"]=="finite_candidate"})
    counts=Counter()
    reused=0
    draft=out.with_suffix(".part")
    with pq.ParquetWriter(draft,FIELDS,compression="zstd") as writer:
        buffer=[]
        for c in sorted(set(comp[comp>=0])):
            select=comp==c
            path=root/f"reference/component-{c:04d}/private_c0_unfiltered.npz"
            rows=component_candidates(df.loc[select].reset_index(drop=True),claims[select],entry["spec"],path,
                                      native_modes=True,cached_finite=cached,dispatch=dispatch)
            for row in rows:
                packed=flatten(row,int(c))
                reused+=int(packed["member_key"] in cached and packed["status"]=="finite_candidate")
                counts[packed["status"]]+=1
                buffer.append(packed)
                if len(buffer)==4096:
                    writer.write_table(pa.Table.from_pylist(buffer,schema=FIELDS));buffer=[]
        if buffer:
            writer.write_table(pa.Table.from_pylist(buffer,schema=FIELDS))
    if reused!=len(cached):
        raise ValueError("An already-finite physical state was lost")
    draft.replace(out)
    rec=dict(ticket=ticket,sha256=digest(out),counts=dict(counts),reused_finite=reused,
             without_component=int((comp<0).sum()),qualified_detections=len(df))
    save_json(marker,rec)
    return rec


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("sample",choices=["s82","ordinary","all"])
    p.add_argument("start",type=int)
    p.add_argument("stop",type=int)
    p.add_argument("workers",type=int)
    a=p.parse_args()
    if not os.getenv("SLURM_JOB_ID") or not 1<=a.workers<=int(os.environ["SLURM_CPUS_PER_TASK"]):
        p.error("Use allocated Slurm CPUs")
    base=Path(os.environ["PSCRATCH"])/"deep-proper-motion"
    root=base/"v2.4/joint"
    if digest(root/"catalogue/v22_catalogue_ownership_summary.json")!=CLOSURE:
        raise ValueError("Wrong frozen catalogue")
    entries,_=registry(root)
    if a.sample=="s82":
        known={k.stem for k in (base/"v2.5/private_s82_exit").glob("*.parquet")}
        indices=[i for i,v in enumerate(entries) if v["core"] in known]
        if len(indices)!=397:raise ValueError("Changed S82 opportunity footprint")
    elif a.sample=="ordinary":
        indices=list(np.linspace(0,len(entries)-1,8,dtype=int))
    else:
        indices=list(range(len(entries)))
    if not 0<=a.start<a.stop<=len(indices):p.error("Range outside frozen sample")
    total=Counter()
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        for rec in pool.map(one,[(base,int(i)) for i in indices[a.start:a.stop]]):
            total.update(rec["counts"])
    save_json(base/f"v2.6/public/v26_increment_{a.sample}_{a.start}_{a.stop}_summary.json",
              dict(cores=a.stop-a.start,states=dict(total),job=os.environ["SLURM_JOB_ID"]))
