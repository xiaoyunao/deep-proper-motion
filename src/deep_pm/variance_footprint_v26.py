"""Registered spatial sample of final dark-source conditional measurement error."""
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import os
from pathlib import Path

import duckdb
import healpy as hp
import numpy as np
import pandas as pd

from .centroid_budget_v25 import one
from .io import digest, save_json
from .paper_readout_v25 import CLOSURE
from .reference_visits_v26 import read


def weighted(x,w):
    order=np.argsort(x,kind="stable")
    x,w=np.asarray(x)[order],np.asarray(w)[order]
    return np.interp([.16,.5,.84],(w.cumsum()-.5*w)/w.sum(),x).tolist()


def process(task):
    root,work,entry,slots,stratum=task
    path=work/"private_error"/(entry["core"]+".parquet")
    marker=path.with_suffix(".json")
    ticket=[entry["source_receipt_sha256"],digest(Path(__file__).with_name("centroid_budget_v25.py")),CLOSURE,stratum]
    if marker.exists():
        proof=read(marker)
        if proof["ticket"]!=ticket or proof["sha"]!=digest(path):
            raise ValueError("Changed sampled sources")
        return
    records=one((root,entry,set(slots)))
    df=pd.DataFrame(records)
    if len(df):
        df["weight"]=stratum*df.stratum_n/df.sampled
        df["core"]=entry["core"]
    df.to_parquet(path,index=False)
    save_json(marker,dict(sha=digest(path),ticket=ticket,n=len(records)))


def run(base):
    root=base/"v2.4/joint"
    if digest(root/"catalogue/v22_catalogue_ownership_summary.json")!=CLOSURE:
        raise ValueError("Wrong final source registration")
    work=base/"v2.6"
    (work/"private_error").mkdir(exist_ok=True)
    entries=read(root/"registration/private_full_coordinate_plan.json")["cores"]
    ra,dec=np.array([[np.mean(e["spec"][s]) for s in ("ra","dec")] for e in entries]).T
    cell=hp.ang2pix(8,ra%360,dec,lonlat=True)
    ids=[]
    for pix in np.unique(cell):
        ix=np.flatnonzero(cell==pix)
        choose=min(ix,key=lambda i:sha256(("v26-err:"+entries[i]["core"]).encode()).digest())
        ids.append((entries[choose],len(ix)))
    keys=pd.DataFrame({"core":[e["core"] for e,_ in ids]})
    with duckdb.connect(str(root/"catalogue/catalogue.duckdb"),read_only=True) as db:
        db.register("selected",keys)
        slots=db.sql("select core,slot from accepted semi join selected using(core) where magnitude>=21 and magnitude<23").fetchdf()
    groups=slots.groupby("core").slot.agg(list).to_dict()
    with ProcessPoolExecutor(max_workers=min(10,int(os.environ["SLURM_CPUS_PER_TASK"]))) as pool:
        for _ in pool.map(process,[(root,work,e,groups.get(e["core"],[]),n) for e,n in ids]):
            pass
    rows=pd.concat([pd.read_parquet(work/"private_error"/(e["core"]+".parquet")) for e,n in ids],ignore_index=True)
    rows["mag"]=rows.r.astype(int)
    rows["span_group"]=pd.cut(rows.span,[0,8,12,16,20,100],include_lowest=True)
    rows["seeing_group"]=pd.cut(rows.seeing,[0,1.2,1.6,2,20],include_lowest=True)
    result={}
    for by in (["mag","single"],["mag","span_group"],["mag","seeing_group"],["mag","instrument"],["mag","bands"]):
        view=[]
        for k,g in rows.groupby(by,observed=True):
            if len(g)<5:
                continue
            rec=dict(stratum=list(map(str,k)),n=len(g),cores=g.core.nunique(),design_weight_sum=float(g.weight.sum()))
            for q in ("east","north","trace","floor_trace"):
                rec[q]=[weighted(col,g.weight) for col in np.stack(g[q]).T]
            rec["half_nsc_fractional_sigma_gain"]=weighted(1-np.sqrt(1-.75*np.stack(g.trace)[:,1]),g.weight)
            view.append(rec)
        result["+".join(by)]=view
    save_json(work/"public/v26_error_budget_summary.json",dict(cores=len(ids),spatial_nside=8,sampled=len(rows),
        measured_cores=rows.core.nunique(),axis_order=["SDSS","NSC","reference"],floor_order=["SDSS","NSC"],
        selection="One hashed core per occupied NSIDE8 registration-centre stratum, then up to 24 hashed final physical members per run/magnitude stratum. Inverse inclusion weights.",
        bins=result,unit="fraction of fixed-W0 conditional PM variance; group spatial offsets outside the C0 draw covariance require separate measurement."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
