"""Free PM of complete physical holdout identities with the frozen joint C0 graph."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import os
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd

from .astrometry import project, years
from .coordinate_metric import fit_vector_motion, forward_jacobian, native_covariance
from .continuous_reference import reference_frame
from .io import digest, save_json
from .reference_visits_v26 import read
from .standard_motion import icrs_motion


def regroup(base):
    work=base/"v2.6"
    intake=read(work/"reference-intake/receipt.json")
    parent=base/"v2.4/joint/registration/private_full_coordinate_plan.json"
    if digest(parent)!=intake["ticket"]["plan"]:
        raise ValueError("Wrong full-footprint registry")
    manifest={}
    count=0
    for entry in read(parent)["cores"]:
        core=entry["core"]
        proof=read(work/"visits"/(core+".json"))
        if proof["ticket"]["source"]!=entry["source_receipt_sha256"]:
            raise ValueError("Different physical data")
        if proof["rows"]:
            path=work/"visits"/(core+".parquet")
            if digest(path)!=proof["sha256"]:
                raise ValueError("Changed visit table")
            manifest[core]=proof["sha256"]
        count+=proof["rows"]
    if count!=intake["rows"]:
        raise ValueError("Lost or repeated graph measurements")
    out=work/"by-reference"
    if (out/"receipt.json").exists():
        if read(out/"input.json")!=manifest:
            raise ValueError("Incompatible physical visits")
        return
    stage=work/("by-reference-"+os.environ["SLURM_JOB_ID"])
    stage.mkdir()
    with duckdb.connect() as db:
        db.execute("SET threads="+os.environ["SLURM_CPUS_PER_TASK"])
        db.execute("SET memory_limit='10GB'")
        db.execute(f"SET temp_directory='{stage}/spill'")
        db.execute(f"""COPY (SELECT *,hash(reference)%512 AS bucket
                           FROM read_parquet('{work}/visits/*.parquet',union_by_name=true))
                    TO '{stage}/parts' (FORMAT PARQUET, PARTITION_BY(bucket), COMPRESSION ZSTD)""")
        recount=db.sql(f"SELECT count(*) FROM read_parquet('{stage}/parts/*/*.parquet')").fetchone()[0]
        if recount!=count:
            raise ValueError("Reference repartition did not conserve rows")
    save_json(stage/"input.json",manifest)
    save_json(stage/"receipt.json",dict(rows=count,input=digest(stage/"input.json"),buckets=512))
    stage.rename(out)


@lru_cache(maxsize=4)
def calibration(path):
    with np.load(path,allow_pickle=False) as data:
        names=pd.Index(data["names"].astype(str))
        offsets=data["position"]
        draws=data["draws"]
    centered=draws-draws.mean(axis=1,keepdims=True)
    cov=np.einsum("gdi,gdj->gij",centered,centered)/(draws.shape[1]-1)
    return reference_frame(path),names,offsets,draws,cov,digest(path)


def solve(frame, graph):
    center,names,offset,draw,gcov,sha=calibration(graph)
    indices=names.get_indexer(frame["group"])
    if min(indices)<0:
        raise ValueError("Component has no solved group")
    ra,dec=frame.ra_deg.to_numpy(),frame.dec_deg.to_numpy()
    jac=forward_jacobian(ra,dec,center)
    back=np.linalg.inv(jac)
    common=back@gcov[indices]@back.transpose(0,2,1)
    keep=np.diagonal(common,axis1=1,axis2=2).max(axis=1)<=12.**2
    g=indices[keep]
    f=frame.loc[keep].reset_index(drop=True)
    if not len(f):
        return [],sha
    xy=project(ra[keep],dec[keep],center)-offset[g]
    j=jac[keep]
    c=j@native_covariance(f[["sigma_e","sigma_n"]].to_numpy())@j.transpose(0,2,1)
    t=years(f.observation_time)
    early=f.survey.eq("SDSS").to_numpy()
    exposures=f.exposure_id.to_numpy()
    colors=f.color.to_numpy(float)
    magnitudes=f.magnitude.to_numpy(float)
    held=f.is_holdout.to_numpy()
    rows=[]
    for ref,ix in f.groupby("reference",sort=False).indices.items():
        e=early[ix]
        if not e.any() or e.all() or np.ptp(t[ix])<5 or np.ptp(t[ix][~e])<.6:
            continue
        model=fit_vector_motion(xy[ix],t[ix],c[ix],2015.5)
        response=-np.einsum("pni,ndi->dp",model.influence,draw[g[ix]])
        covariance=model.cov+np.cov(response,rowvar=False)
        state=icrs_motion(*model.coeff,center,covariance)
        pm=state["pm_icrs_masyr"]
        h=state["state_jacobian"][[1,3]]@model.influence.reshape(4,-1)
        h=h.reshape(2,-1,2)
        # The strongest early physical run is used for a grouped sensitivity
        # interval; synchronously sampled frame responses are kept separately.
        lever=np.linalg.norm(h[:,e,:],axis=(0,2))
        main=exposures[ix][e][np.argmax(lever)]
        col=colors[ix][e]
        col=col[np.isfinite(col)&(col>-1)&(col<4)]
        mag=magnitudes[ix][e]
        mag=mag[np.isfinite(mag)]
        rows.append(dict(reference=ref,held=bool(held[ix[0]]),ra=state["position_deg"][0],dec=state["position_deg"][1],
            e=pm[0],n=pm[1],se=state["pm_error_masyr"][0],sn=state["pm_error_masyr"][1],visits=len(ix),
            years=model.span,runs=len(set(exposures[ix][e])),dominant_run=main,
            r=np.median(mag) if len(mag) else np.nan,gi=np.median(col) if len(col) else np.nan,
            common_draw=(response@state["state_jacobian"][[1,3]].T).astype("float32").ravel()))
    return rows,sha


def one(task):
    base,bucket=task
    work=base/"v2.6"
    part=work/f"by-reference/parts/bucket={bucket}"
    files=sorted(part.glob("*.parquet"))
    root=base/"v2.4/joint"
    output=work/"private_galaxy_pm"
    output.mkdir(exist_ok=True)
    path=output/f"{bucket}.parquet"
    marker=path.with_suffix(".json")
    ticket=dict(parent=digest(work/"by-reference/receipt.json"),code=digest(Path(__file__)),
                parts=[digest(p) for p in files])
    if marker.exists():
        proof=read(marker)
        if proof["ticket"]!=ticket or proof["sha256"]!=digest(path):
            raise ValueError("Different galaxy motion checkpoint")
        return proof["count"]
    required=["reference","group","sigma_e","sigma_n","ra_deg","dec_deg","observation_time","survey",
              "exposure_id","magnitude","color","is_holdout","component"]
    frame=pd.concat([pd.read_parquet(p,columns=required) for p in files],ignore_index=True)
    ready={r["component"] for r in read(root/"graph/v22_global_graph_summary.json")["components"] if r["status"]=="ready"}
    rows=[]
    graphs={}
    for component,sub in frame[frame.component.isin(ready)].groupby("component"):
        rr,sha=solve(sub,root/f"reference/component-{component:04d}/private_c0_unfiltered.npz")
        for row in rr:
            row["component"]=int(component)
        graphs[str(component)]=sha
        rows.extend(rr)
    df=pd.DataFrame(rows)
    # Two independent frames cannot be implicitly averaged into one motion.
    # Keep separate fits in private data; resolve only for the sky statistic.
    tmp=path.with_suffix(".part")
    df.to_parquet(tmp,index=False,compression="zstd")
    tmp.replace(path)
    save_json(marker,dict(ticket=ticket,graphs=graphs,count=len(df),sha256=digest(path)))
    return len(df)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("operation",choices=["regroup","fit"])
    p.add_argument("--start",type=int,default=0)
    p.add_argument("--stop",type=int,default=512)
    p.add_argument("--workers",type=int,default=1)
    a=p.parse_args()
    if not os.getenv("SLURM_JOB_ID") or not 1<=a.workers<=int(os.environ["SLURM_CPUS_PER_TASK"]):
        p.error("Use allocated Slurm CPUs")
    base=Path(os.environ["PSCRATCH"])/"deep-proper-motion"
    if a.operation=="regroup":
        regroup(base)
    else:
        with ProcessPoolExecutor(max_workers=a.workers) as pool:
            total=sum(pool.map(one,[(base,i) for i in range(a.start,a.stop)]))
        print("completed",a.start,a.stop,total)
