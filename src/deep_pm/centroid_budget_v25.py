"""Quantify SDSS, NSC, and reference contributions on fixed dark-star candidates."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from .astrometry import years
from .continuous_reference import verify_directory
from .coordinate_metric import native_covariance, projected_covariance
from .exposure_catalogues import coordinates
from .faint_covariance_v23 import components
from .full_coordinate_sources import saved_reference_response
from .io import digest, save_json
from .paper_readout_v25 import BASELINE, CLOSURE
from .stereographic import from_record
from .stream_json import array_items


def one(task):
    root, entry, *options = task
    accepted = options[0] if options else None
    label=entry["core"]
    folder=root/"sources"/label
    path=folder/"private_standard_motion.json.gz"
    if digest(path)!=json.loads((folder/"v22_source_core_summary.json").read_text())["private_output_sha256"][path.name]:
        raise ValueError("Changed frozen PM state")
    rows=[]
    for slot,row in enumerate(array_items(path)):
        if accepted is not None and slot not in accepted:
            continue
        r=row["magnitude"]
        if r is None or not 21<=r<23:
            continue
        key=sha256(("v25-variance:"+min(row["detection_ids"])).encode()).hexdigest()
        rows.append((key,row))
    # Predeclared upper bound per magnitude/run stratum within each core.
    samples={}
    populations={}
    for key,row in sorted(rows,key=lambda pair:pair[0]):
        name=(int(row["magnitude"]),row["information"]["sdss_physical_runs"]==1)
        populations[name]=populations.get(name,0)+1
        chosen=samples.setdefault(name,[])
        if len(chosen)<24:
            chosen.append(row)
    wanted={d for group in samples.values() for row in group for d in row["detection_ids"]}
    if not wanted:
        return []
    source=Path(entry["source"])
    if digest(verify_directory(source,("detections.csv",)))!=entry["source_receipt_sha256"]:
        raise ValueError("Changed source measurements")
    fields=["detection_id","survey","observation_time","ra_deg","dec_deg","sigma_east_mas","sigma_north_mas","fwhm","exposure_id"]
    if accepted is not None:
        fields.extend(["instrument","band"])
    measurements=pd.read_csv(source/"detections.csv",usecols=fields,low_memory=False)
    selected=measurements.loc[measurements.detection_id.isin(wanted)].set_index("detection_id",drop=False,verify_integrity=True)
    if len(selected)!=len(wanted):raise ValueError("Missing physical observations")
    cones={}
    for name,obs in measurements.loc[measurements.survey.eq("SDSS")].groupby("exposure_id"):
        valid=np.isfinite(obs.ra_deg+obs.dec_deg)
        sky=coordinates(obs.ra_deg.loc[valid],obs.dec_deg.loc[valid])
        if len(sky)>=2:cones[name]=cKDTree(sky)
    out=[]
    for (mag,single), group in samples.items():
        for row in group:
            obs=selected.loc[row["detection_ids"]]
            sig=np.hypot(obs[["sigma_east_mas","sigma_north_mas"]].to_numpy(),50.)
            h,idx=saved_reference_response(row,obs,years(obs.observation_time),sig)
            np.testing.assert_array_equal(idx,np.arange(len(obs)))
            center=from_record(row)
            c=projected_covariance(obs.ra_deg,obs.dec_deg,center,native_covariance(sig))
            split,_=components(h,c,row["robust_weight"],obs.survey.to_numpy(),row["state_jacobian"])
            ref=np.asarray(row["reference_icrs_covariance"])[np.ix_([1,3],[1,3])]
            total=np.asarray(row["covariance"])[np.ix_([1,3],[1,3])]
            np.testing.assert_allclose(total,split["SDSS"]+split["NSC"]+ref,rtol=5e-7,atol=2e-5)
            fraction=[np.trace(m)/np.trace(total) for m in (split["SDSS"],split["NSC"],ref)]
            early=obs.loc[obs.survey.eq("SDSS")].sort_values("observation_time").iloc[0]
            tree=cones.get(early.exposure_id)
            prox=np.nan
            if tree is not None:
                chord=tree.query(coordinates([early.ra_deg],[early.dec_deg]),k=2)[0][0,1]
                prox=np.rad2deg(2*np.arcsin(chord/2))*3600
            fwhm=obs.loc[obs.survey.eq("NSC"),"fwhm"].dropna()
            if accepted is not None:
                axis=np.stack([np.diag(m)/np.diag(total) for m in (split["SDSS"],split["NSC"],ref)],axis=1)
                floor=projected_covariance(obs.ra_deg,obs.dec_deg,center,native_covariance(np.full_like(sig,50.)))
                floors,_=components(h,floor,row["robust_weight"],obs.survey.to_numpy(),row["state_jacobian"])
                late=obs[obs.survey.eq("NSC")]
                out.append(dict(r=row["magnitude"],single=single,span=np.ptp(years(obs.observation_time)),
                    instrument="+".join(sorted(set(late.instrument.dropna().astype(str)))),
                    bands="+".join(sorted(set(late.band.dropna().astype(str)))),nights=int(np.unique(np.floor(late.observation_time)).size),
                    seeing=np.median(fwhm) if len(fwhm) else np.nan,neighbor=prox,stratum_n=populations[(mag,single)],
                    sampled=len(group),east=axis[0].tolist(),north=axis[1].tolist(),trace=fraction,
                    floor_trace=[np.trace(floors[s])/np.trace(total) for s in ("SDSS","NSC")]))
                continue
            out.append([mag,int(single),*fraction,np.median(fwhm) if len(fwhm) else np.nan,prox])
    return out


def run(base, output, workers):
    root=base/"joint"
    if digest(root/"catalogue/v22_catalogue_ownership_summary.json")!=CLOSURE:
        raise ValueError("Different source baseline")
    plan=root/"registration/private_full_coordinate_plan.json"
    entries=json.loads(plan.read_text())["cores"]
    selection=[entries[i] for i in np.linspace(0,len(entries)-1,32,dtype=int)]
    with ProcessPoolExecutor(max_workers=workers) as executor:
        subsets=list(executor.map(one,[(root,e) for e in selection]))
    rows=np.asarray([x for part in subsets for x in part])
    if len(rows)==0:raise ValueError("Missing fixed dark sample")
    bins={}
    def summarize(r):
        output={"n":len(r)}
        if len(r)>=5:
            output.update(fraction_p16_p50_p84=np.quantile(r[:,2:5],[.16,.5,.84],axis=0).tolist(),
                          nsc_half_axis_noise_reduction_median_percent=float(100*np.median(1-np.sqrt(1-.75*r[:,3]))))
        return output
    for lo in (21,22):
        for count in (0,1):
            group=rows[(rows[:,0]==lo)&(rows[:,1]==count)]
            bins[f"{lo}-{lo+1} {'single' if count else 'multiple'}"]=dict(total=summarize(group),
                nsc_seeing_le_1p5=summarize(group[group[:,5]<=1.5]),
                nsc_seeing_gt_1p5=summarize(group[group[:,5]>1.5]),
                sdss_neighbor_le_3=summarize(group[group[:,6]<=3]),
                sdss_neighbor_gt_3=summarize(group[group[:,6]>3]),
                missing_nsc_seeing=int(np.isnan(group[:,5]).sum()),missing_sdss_neighbor=int(np.isnan(group[:,6]).sum()))
    save_json(output,dict(baseline=BASELINE,closure_sha256=CLOSURE,registered_pilot_cores=len(selection),
        sources=len(rows), survey_order=["SDSS","NSC","reference"],bins=bins,
        scope="Conditional fixed-member fixed-weight 2D covariance. Seeing is observed NSC median FWHM; neighbor is nearest other normalized detection in earliest SDSS exposure. Model half-noise effect halves entire independent NSC standard deviation at fixed estimator and is an optimistic conditional scenario.",
        slurm_job=os.environ["SLURM_JOB_ID"]))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("base",type=Path);p.add_argument("output",type=Path)
    p.add_argument("--workers",type=int,default=6)
    a=p.parse_args()
    if not os.getenv("SLURM_JOB_ID") or not 1<=a.workers<=int(os.environ["SLURM_CPUS_PER_TASK"]):
        p.error("Use assigned Slurm CPUs")
    run(a.base,a.output,a.workers)
