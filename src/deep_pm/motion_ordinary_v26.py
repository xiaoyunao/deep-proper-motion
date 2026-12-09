"""Evaluate bounded ground-only candidates in metadata-selected ordinary fields."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import os

import numpy as np
import pandas as pd
from .__main__ import tomllib
from .allband_qso import physical_candidates
from .associate import static_tracks
from .astrometry import project, unproject, years
from .continuous_reference import verify_directory
from .coordinate_metric import forward_jacobian, native_covariance
from .exposure_catalogues import coordinates
from .full_coordinate_sources import component_map, reference_context
from .full_reference_run import local_support
from .incremental_catalogue_v26 import adjacent, registry
from .incremental_motion_v25 import prior_claims
from .io import digest, save_json
from .motion_rescue_v26 import generate, VMAX
from .precision_v03 import calibration_groups
from .reference_visits_v26 import read
from .validation import gaia_labels, ratio


def truth_recovered(method, survey, labels, target, count):
    for members in method:
        ix=np.asarray(members,dtype=int)
        if len(ix)>=.7*count and len(set(survey[ix]))==2 and np.all(labels[ix]==target):
            return True
    return False


def one(task):
    base,i=task
    root=base/"v2.4/joint"
    work=base/"v2.6/private_motion/ordinary"
    entries,axes=registry(root)
    entry=entries[i]
    core=entry["core"]
    path=work/(core+".parquet")
    marker=path.with_suffix(".json")
    ticket=[entry["source_receipt_sha256"],digest(Path(__file__)),digest(Path(__file__).with_name("motion_rescue_v26.py"))]
    if marker.exists():
        p=read(marker)
        # The subsequent change to the challenge readout did not alter the
        # ground-only generator. Reuse completed ordinary numerical results.
        legacy_rescue="c293a71b50349fba6d10b265c634ca8d54ed91af45145a6b5152c329a619e2c4"
        allowed=[ticket]+[[ticket[0],s,legacy_rescue] for s in (
            "fcbb55376a25fa930ec666758b8b241787fa1d4069bbfeffabd8d48d25212774",
            "ce18b20639c39d4032dcb78a131567a32c19ee80cf3c5b6f87b7a7859a913b24")]
        allowed.append([ticket[0],"d591a973aec8f16e8d03ef9b264c2f7780a36a3c9f77c0c457425870878afe7b",
                        "807d04f19028a0aefde827cf19e8afa336c0255c6513afadbdf7a13a847964a5"])
        if p["ticket"] not in allowed or p["sha"]!=digest(path):
            raise ValueError("Changed bounded motion probe")
        return p
    source=Path(entry["source"])
    if digest(verify_directory(source,("detections.csv","validation/gaia.csv")))!=ticket[0]:
        raise ValueError("Changed frozen motion field")
    cen=tuple(np.mean(entry["spec"][axis]) for axis in ("ra","dec"))
    centre=coordinates([cen[0]],[cen[1]])[0]
    radius=.025
    # Search halo is fixed from the motion boundary and 35 years, independent
    # of validation labels. Central ownership is at the Gaia comparison epoch.
    outer=radius+35*VMAX/3600000.+.002
    parts=[]
    for c in pd.read_csv(source/"detections.csv",chunksize=100000,low_memory=False):
        sky=coordinates(c.ra_deg,c.dec_deg)
        parts.append(c[(sky@centre>=np.cos(np.deg2rad(outer)))&physical_candidates(c)])
    f=pd.concat(parts,ignore_index=True)
    f["group"]=calibration_groups(f)
    mapping,_=component_map(str(root))
    comp=f["group"].map(mapping).fillna(-1).to_numpy()
    claims=prior_claims(root,adjacent(entries,axes,i))
    results=[];assess=[];counts=Counter()
    for c in set(comp[comp>=0]):
        d=f.loc[comp==c].reset_index(drop=True)
        graph=root/f"reference/component-{int(c):04d}/private_c0_unfiltered.npz"
        center,solution,names,draws,_=reference_context(str(graph))
        support,_=local_support(d.ra_deg,d.dec_deg,center,d["group"].to_numpy(),names,draws)
        d=d.loc[support].reset_index(drop=True)
        if not len(d) or d.survey.nunique()<2:
            continue
        native=native_covariance(d[["sigma_east_mas","sigma_north_mas"]].to_numpy(),50.)
        x=project(d.ra_deg,d.dec_deg,center)-np.array([solution[g][0] for g in d["group"]])
        ra,dec=unproject(x,center).T
        xy=project(ra,dec,cen); t=years(d.observation_time)
        j=forward_jacobian(ra,dec,cen)
        cov=j@native@j.transpose(0,2,1)
        survey=d.survey.to_numpy();exp=d.exposure_id.to_numpy()
        nsc=survey=="NSC"
        tracks=static_tracks(xy,exp,1000.,sky_center=cen)
        saturated=len(d)>1800 or len(set(exp))>100
        if saturated:
            mine=[]; qa={"seed_limit":True}
            counts["dense_or_high_cadence_field"]+=1
        else:
            mine,qa=generate(xy,t,cov,survey,exp)
            fake=xy.copy();fake[~nsc,0]+=7000
            negative,_=generate(fake,t,cov,survey,exp)
            counts["shifted_tracks"]+=len(negative)
        counts["bound_hit"]+=int(qa["seed_limit"])
        for idx in mine:
            ids=d.detection_id.to_numpy()[np.asarray(idx,dtype=int)].tolist()
            results.append(dict(component=int(c),ids=ids,baseline_member_claims=len(claims.intersection(ids))))
        # Bright DR3 is opened only after final ground hypotheses are frozen.
        g=pd.read_csv(source/"validation/gaia.csv",dtype={"source_id":str},low_memory=False)
        if not {"phot_g_mean_mag","pmra","pmdec","parallax","ruwe","pmra_error","pmdec_error","ref_epoch"}<=set(g):
            counts["no_validation_schema"]+=1
            continue
        cfg=dict(gaia_max_ruwe=1.4,gaia_max_pm_error=.5,gaia_max_parallax_for_linear_truth=10,
                 truth_mode="annual_parallax",gaia_max_parallax_nearby=2000,gaia_detection_gate_mas=500)
        labels,g=gaia_labels(d,xy,t,np.sqrt(np.diagonal(cov,axis1=1,axis2=2)),g,cen,cfg)
        pos=project(g.ra,g.dec,cen)+(2015.5-g.ref_epoch.to_numpy())[:,None]*g[["pm_tangent_x","pm_tangent_y"]].to_numpy()
        for k in np.flatnonzero((np.linalg.norm(pos,axis=1)<radius*3600000)&g.truth_reliable&g.phot_g_mean_mag.lt(20.)):
            true=np.flatnonzero(labels==k)
            eligible=len(true)>1 and len(set(survey[true]))==2
            if not eligible:
                continue
            assess.append(dict(id=str(g.iloc[k].source_id),speed=float(np.hypot(g.pmra[k],g.pmdec[k])),gmag=g.phot_g_mean_mag[k],
                         static=truth_recovered(tracks,survey,labels,k,len(true)),rescue=truth_recovered(mine,survey,labels,k,len(true)),bounded=qa["seed_limit"],n=len(true),parallax=g.parallax[k]))
    pd.DataFrame(assess).to_parquet(path,index=False)
    pd.DataFrame(results).to_parquet(work/(core+".members.parquet"),index=False)
    rec=dict(ticket=ticket,sha=digest(path),counts=dict(counts),tracks=len(results),n=len(assess))
    save_json(marker,rec)
    return rec


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    base=Path(os.environ["PSCRATCH"])/"deep-proper-motion"
    out=base/"v2.6/private_motion/ordinary"
    out.mkdir(parents=True,exist_ok=True)
    entries,_=registry(base/"v2.4/joint")
    chosen=np.linspace(0,len(entries)-1,48,dtype=int)
    with ProcessPoolExecutor(max_workers=min(8,int(os.environ["SLURM_CPUS_PER_TASK"]))) as pool:
        rec=list(pool.map(one,[(base,int(i)) for i in chosen]))
    frames=[pd.read_parquet(out/(entries[i]["core"]+".parquet")) for i in chosen]
    ready=pd.concat(frames,ignore_index=True)
    bins={}
    if len(ready):
        if ready.id.duplicated().any():
            raise ValueError("Repeated bright truth across ordinary windows")
        for lo,hi in [(0,50),(50,100),(100,300),(300,1000),(1000,np.inf)]:
            s=ready[ready.speed.between(lo,hi,inclusive="left")]
            bins[str(lo)]=dict(opportunity=len(s),static=ratio(int(s.static.sum()),len(s)),rescue=ratio(int(s.rescue.sum()),len(s)),
                union=ratio(int((s.static|s.rescue).sum()),len(s)),bounded=int(s.bounded.sum()))
    save_json(base/"v2.6/public/v26_motion_ordinary_summary.json",dict(cores=len(chosen),bins=bins,
          diagnostics=dict(sum((Counter(r["counts"]) for r in rec),Counter())),candidate_tracks=sum(r["tracks"] for r in rec),
          scope="0.025 degree central circles, independently registered across the footprint. Bright DR3 detection-level truth only; bounded searches and positional controls." ))
