"""Free GLS motions and disjoint exposure diagnostics on held reference galaxies."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path
from time import monotonic

import numpy as np
import pandas as pd

from .astrometry import project, years
from .continuous_reference import verify_directory
from .coordinate_metric import (covariance_of_estimator, design_matrix, fit_vector_motion,
                                forward_jacobian, native_covariance, projected_covariance, reference_covariance)
from .dcr_geometry import zenith_vectors
from .exposure_catalogues import coordinates, inside
from .full_coordinate_sources import component_map, reference_context
from .full_reference_run import local_support
from .io import digest, save_json
from .paper_readout_v25 import BASELINE, CLOSURE
from .standard_motion import icrs_motion


def feature(frame, center, observed):
    # Use only Blanco/DECam g, the bounded instrument/band of the earlier geometry trial.
    instrument=frame.instrument.astype(str).str.lower()
    chosen=(instrument.isin(["c4d","decam"]) & frame.band.eq("g")).to_numpy()
    x=np.zeros((len(frame),2))
    if not chosen.any() or not np.isfinite(observed):
        return x
    a,d=np.deg2rad(frame.loc[chosen,["ra_deg","dec_deg"]].to_numpy().T)
    direction=coordinates(np.rad2deg(a),np.rad2deg(d))
    east=np.column_stack((-np.sin(a),np.cos(a),np.zeros_like(a)))
    north=np.cross(direction,east)
    z=frame.loc[chosen,["zenith_icrs_x","zenith_icrs_y","zenith_icrs_z"]].to_numpy()
    cosz=np.einsum("ni,ni->n",z,direction)
    admitted=cosz>.2
    local=np.zeros((len(z),2))
    for i,axes in enumerate((east,north)):
        local[admitted,i]=np.einsum("ni,ni->n",z[admitted],axes[admitted])/cosz[admitted]
    J=forward_jacobian(np.rad2deg(a),np.rad2deg(d),center)
    x[chosen]=(observed-1.2)*np.einsum("nij,nj->ni",J,local)
    return x


def measured_fit(frame, center, solution, fields):
    c=projected_covariance(frame.ra_deg,frame.dec_deg,center,
                           native_covariance(frame[["sigma_e","sigma_n"]].to_numpy()))
    group=frame["group"].to_numpy()
    offsets=np.stack([solution[g][0] for g in group])
    draw=np.stack([solution[g][1] for g in group],axis=1)
    time=years(frame.observation_time)
    xy=project(frame.ra_deg,frame.dec_deg,center)-offsets
    model=fit_vector_motion(xy,time,c,2015.5)
    common,_=reference_covariance(model.influence,draw)
    state=icrs_motion(model.coeff[0],model.coeff[1],center,model.cov+common)
    jac=state["state_jacobian"][[1,3]]
    early=frame.exposure_id.str.startswith("SDSS:").to_numpy()
    contributions=[]
    for condition in (early,~early):
        term=covariance_of_estimator(model.influence[:,condition,:],c[condition],model.weight[condition])
        contributions.append(float(np.trace(jac@term@jac.T)))
    rgb=frame.color.to_numpy(float)
    rgb=rgb[early & np.isfinite(rgb) & (rgb>-1) & (rgb<4)]
    observed=np.median(rgb) if len(rgb) else np.nan
    delta=feature(frame,center,observed)
    angle=design_matrix(time,2015.5)
    nuisance=np.einsum("pni,ni->p",model.influence,delta)
    perpendicular=delta-np.einsum("nip,p->ni",angle,nuisance)
    weights=np.linalg.inv(c)*model.weight[:,None,None]
    cross=np.einsum("ni,nij,nj->n",perpendicular,weights,model.residual)
    info=np.einsum("ni,nij,nj->n",perpendicular,weights,perpendicular)
    # Preserve physical exposure membership for strict nonoverlap of the diagnostic.
    zen=frame.instrument.astype(str).str.lower().isin(["c4d","decam"]) & frame.band.eq("g")
    terms=[(e,float(x),float(y)) for e,x,y,ok in zip(frame.exposure_id,cross,info,zen) if ok and y>0]
    ref=float(np.trace(jac@common@jac.T))
    return [*fields,*state["position_deg"],*state["pm_icrs_masyr"],*state["pm_error_masyr"],
            float(np.ptp(time)),len(time),len(set(frame.exposure_id[early])),*contributions,ref,
            float(observed) if np.isfinite(observed) else None,terms]


def one(task):
    root,output,entry=task
    label=entry["core"];folder=output/"private_held"
    folder.mkdir(parents=True,exist_ok=True)
    result=folder/(label+".json")
    if result.is_file():
        prior=json.loads(result.read_text())
        if prior["implementation"]!=digest(Path(__file__)) or prior["core_input"]!=entry["source_receipt_sha256"]:
            raise ValueError("Changed held galaxy input or implementation")
        return prior
    cache=root/"input"/label
    path=cache/"reference.parquet"
    if digest(path)!=json.loads((cache/"v22_reference_input_core_summary.json").read_text())["parquet_sha256"]:
        raise ValueError("Changed reference extraction")
    frame=pd.read_parquet(path)
    n=len(frame)
    frame=frame.loc[frame.is_holdout].copy()
    # Tie the held sample to objects with a reference anchor inside this core.
    on=inside(frame.ra_deg.to_numpy(),frame.dec_deg.to_numpy(),entry["spec"])
    frame=frame.loc[frame.reference.isin(frame.reference.loc[on])]
    source=Path(entry["source"])
    if digest(verify_directory(source,("detections.csv",)))!=entry["source_receipt_sha256"]:
        raise ValueError("Changed physical observation times")
    columns=["detection_id","observation_time","instrument","band","color"]
    part=pd.concat([f.loc[f.detection_id.isin(frame.detection_id)]
                    for f in pd.read_csv(source/"detections.csv",usecols=columns,chunksize=150000)],ignore_index=True)
    frame=frame.merge(part,on="detection_id",how="left",validate="one_to_one")
    known=np.isfinite(frame.observation_time)
    frame=frame.loc[known].reset_index(drop=True)
    for field in ("zenith_icrs_x","zenith_icrs_y","zenith_icrs_z"):frame[field]=np.nan
    role=frame.instrument.astype(str).str.lower().isin(["c4d","decam"]) & frame.band.eq("g")
    if role.any():
        from astropy.time import Time
        times,ix=np.unique(frame.observation_time.loc[role],return_inverse=True)
        z=zenith_vectors(Time(times,format="mjd",scale="tt").utc.mjd)
        frame.loc[role,["zenith_icrs_x","zenith_icrs_y","zenith_icrs_z"]]=z[ix]
    mapping,_=component_map(str(root))
    frame["component"]=mapping.reindex(frame["group"]).fillna(-1).to_numpy(int)
    outputs=[]
    for component,sub in frame.loc[frame.component.ge(0)].groupby("component"):
        center,offsets,names,draws,graph=reference_context(str(root/"reference"/f"component-{component:04d}"/"private_c0_unfiltered.npz"))
        keep,_=local_support(sub.ra_deg,sub.dec_deg,center,sub["group"].to_numpy(),names,draws)
        for ref,g in sub.loc[keep].groupby("reference",sort=False):
            times=years(g.observation_time);es=g.exposure_id.str.startswith("SDSS:").to_numpy()
            if not es.any() or es.all() or np.ptp(times)<5 or np.ptp(times[~es])<.6:continue
            outputs.append(measured_fit(g,center,offsets,[str(ref),int(component),graph]))
    report=dict(implementation=digest(Path(__file__)), core_input=entry["source_receipt_sha256"],
                reference_rows=n, compatible_held_measurements=len(frame), private_motions=outputs)
    save_json(result,report)
    return report


def summaries(frame):
    def pack(a):
        if len(a)<5:return dict(n=len(a))
        e,n=a[:,0],a[:,1];zero=np.median(a,axis=0)
        return dict(n=len(a),median=zero.tolist(),nmad=(1.4826*np.median(abs(a-zero),axis=0)).tolist(),
                    p68=float(np.quantile(np.hypot(e,n),.68)))
    import healpy as hp
    pixels=hp.ang2pix(16,frame[:,0],frame[:,1],lonlat=True)
    pm=frame[:,2:4]
    mx=pack(pm)
    mx["spatial"]=[dict(pixel=int(i),**pack(pm[pixels==i])) for i in sorted(set(pixels))]
    return mx


def run(base, output, workers):
    root=base/"joint"
    if digest(root/"catalogue/v22_catalogue_ownership_summary.json")!=CLOSURE:
        raise ValueError("Wrong baseline")
    plan=root/"registration/private_full_coordinate_plan.json"
    entries=json.loads(plan.read_text())["cores"]
    ids=np.linspace(0,len(entries)-1,40,dtype=int)
    start=monotonic()
    with ProcessPoolExecutor(max_workers=workers) as executor:
        samples=list(executor.map(one,[(root,output,entries[i]) for i in ids],chunksize=1))
    chosen={}
    for i,record in enumerate(samples):
        for source in record["private_motions"]:
            ident=source[0]
            # All aliases of a physical reference identity select the output
            # with most observed positions, independent of fitted PM.
            if ident not in chosen or source[10]>chosen[ident][1][10]:
                chosen[ident]=(i,source)
    values=np.asarray([item[1][3:15] for item in chosen.values()],float)
    if not len(values):raise ValueError("No usable withheld galaxies")
    diagnostics={}
    by_split=(Counter(),Counter())
    for i,source in chosen.values():
        terms=source[-1]
        for exposure,cross,info in terms:
            by_split[i%2][exposure]+=info
    exclusive=[set(by_split[i])-set(by_split[1-i]) for i in range(2)]
    for i in (0,1):
        x=y=0.;n=0
        for k,source in chosen.values():
            if k%2!=i:continue
            pick=[t for t in source[-1] if t[0] in exclusive[i]]
            if pick:n+=1
            x+=sum(t[1] for t in pick);y+=sum(t[2] for t in pick)
        diagnostics[str(i)]=dict(sources=n,distinct_exposures=len(exclusive[i]),
                                score_sum=x,design_information=y,
                                score_over_information_mas=x/y if y>0 else None)
    trace=values[:,9:12]
    save_json(output/"public/v25_held_galaxy_summary.json",dict(baseline=BASELINE,closure_sha256=CLOSURE,
        fit_sample=summaries(values), cores=len(samples), elapsed_seconds=monotonic()-start,
        components=dict(Counter(str(v[1][1]) for v in chosen.values())),
        median_conditional_trace_shares=np.median(trace/trace.sum(axis=1,keepdims=True),axis=0).tolist(),
        trace_order=["SDSS","NSC","common_reference"],
        score_diagnostics=dict(predictor="Local color-centered x tan(z) toward zenith, DECam g; projected away from fitted position and motion. Exclusive exposures in two sky-disjoint diagnostic splits.",
                               split=diagnostics),
        scope="Metadata-selected core pilot; independent reference holdouts, frozen 12 mas support and real observation times. The DCR score holds reference zero points fixed; no joint M1 calibration or product acceptance.",
        slurm_job=os.environ["SLURM_JOB_ID"]))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("base",type=Path);p.add_argument("output",type=Path)
    p.add_argument("--workers",type=int,default=6)
    a=p.parse_args()
    if not os.getenv("SLURM_JOB_ID") or not 1<=a.workers<=int(os.environ["SLURM_CPUS_PER_TASK"]):
        p.error("Use assigned Slurm CPUs")
    run(a.base,a.output,a.workers)
