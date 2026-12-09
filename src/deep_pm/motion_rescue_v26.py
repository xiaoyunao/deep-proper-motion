"""Small-field, bounded late-track and third-epoch recovery without prior target PM."""
from collections import Counter
import json
import os
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from .__main__ import tomllib, detection_arrays
from .associate import static_tracks
from .coordinate_metric import design_matrix, fit_vector_motion, native_covariance, projected_covariance
from .continuous_reference import verify_directory
from .io import digest, save_json
from .validation import gaia_labels

VMAX=2000.
MAX_SEEDS=60000


def generate(xy,t,c,survey,exposure):
    """Search ground-only detections. Retain unresolved components for the audit."""
    trees={}
    for key in np.unique(exposure):
        ix=np.flatnonzero(exposure==key)
        trees[key]=(ix,cKDTree(xy[ix]),np.median(t[ix]),np.ptp(t[ix]),np.max(np.linalg.eigvalsh(c[ix])))
    groups=list(trees)
    sigma=np.sqrt(np.linalg.eigvalsh(c)[:,-1])
    seeds=0
    tracks={}
    for a,early in enumerate(groups):
        ixs,_,_,_,_=trees[early]
        for late in groups[a+1:]:
            jxs,tree,tj,width,var=trees[late]
            if not (survey[jxs[0]]=="NSC" or survey[ixs[0]]=="NSC"):
                continue
            # Every pair is bounded by its actual epoch difference. A third
            # independent time group is required before admitting a trajectory.
            dt=tj-t[ixs]
            active=abs(dt)+width>.6
            for i,hits in zip(ixs[active],tree.query_ball_point(xy[ixs[active]],VMAX*(abs(dt[active])+width)+4*np.hypot(sigma[ixs[active]],np.sqrt(var)))):
                for local in hits:
                    j=jxs[local]
                    duration=t[j]-t[i]
                    if abs(duration)<.6:
                        continue
                    vel=(xy[j]-xy[i])/duration
                    if np.linalg.norm(vel)>VMAX+4*np.hypot(sigma[i],sigma[j])/abs(duration):
                        continue
                    seeds+=1
                    if seeds>MAX_SEEDS:
                        return [],dict(seed_limit=True,seeds=seeds,competitive=0)
                    candidate=[i,j]
                    for other in groups:
                        if other in (early,late):
                            continue
                        ox,ot,tx,tw,ev=trees[other]
                        q=(tx-t[i])/duration
                        pred=xy[i]+vel*(tx-t[i])
                        var_pred=(1-q)**2*c[i]+q*q*c[j]
                        radius=4*np.sqrt(np.linalg.eigvalsh(var_pred)[-1]+ev)+np.linalg.norm(vel)*tw
                        ix=ox[ot.query_ball_point(pred,radius)]
                        if len(ix):
                            q=(t[ix]-t[i])/duration
                            full=(1-q)[:,None,None]**2*c[i]+q[:,None,None]**2*c[j]+c[ix]
                            residual=xy[ix]-(xy[i]+(t[ix]-t[i])[:,None]*vel)
                            score=np.einsum("ni,nij,nj->n",residual,np.linalg.inv(full),residual)
                            order=np.argsort(score)
                            if score[order[0]]<9 and (len(order)==1 or score[order[1]]-score[order[0]]>4):
                                candidate.append(ix[order[0]])
                    key=tuple(sorted(candidate))
                    if key in tracks or len(key)<3:
                        continue
                    ix=np.array(key)
                    when=np.sort(t[ix])
                    if len(np.unique(survey[ix]))<2 or np.ptp(when)<5 or not np.any((when>when[0]+.25)&(when<when[-1]-.25)):
                        continue
                    motion=fit_vector_motion(xy[ix],t[ix],c[ix],2015.5)
                    distance=np.einsum("ni,nij,nj->n",motion.residual,np.linalg.inv(c[ix]),motion.residual)
                    if distance.max()>16 or np.linalg.norm(motion.coeff[1])>VMAX:
                        continue
                    # Predict one entire early run from the remaining observations.
                    # Cpred includes both intercept-slope and axis covariance.
                    e=ix[survey[ix]=="SDSS"][0]
                    lateix=ix[(exposure[ix]!=exposure[e])]
                    if len(lateix)<2 or np.ptp(t[lateix])<.25:
                        continue
                    model=fit_vector_motion(xy[lateix],t[lateix],c[lateix],2015.5)
                    b=design_matrix([t[e]],2015.5)[0]
                    residual=xy[e]-model.predict(t[e])
                    covariance=b@model.cov@b.T+c[e]
                    if residual@np.linalg.solve(covariance,residual)>9:
                        continue
                    tracks[key]=len(key)-.05*float(np.minimum(distance,16).sum())
    # Near-equal overlapping tracks remain ambiguous. Never release two
    # trajectories with the same detection to a high-confidence catalogue.
    chosen=[];occupancy={};ambiguous=set()
    for key,score in sorted(tracks.items(),key=lambda it:(-it[1],it[0])):
        others={occupancy[i] for i in key if i in occupancy}
        if others:
            for k in others:
                if score>=tracks[k]-.5 and not set(key)<=set(k):
                    ambiguous.add(k)
            continue
        chosen.append(key)
        occupancy.update({i:key for i in key})
    return [np.array(k) for k in chosen if k not in ambiguous],dict(seed_limit=False,seeds=seeds,competitive=len(ambiguous))


def one(task):
    root,name,reg,cfg=task
    path=root/name
    if not (path/"detections.csv").exists() or not (path/"validation/gaia.csv").exists():
        return name,None
    receipt=verify_directory(path,("detections.csv","validation/gaia.csv"))
    cache=root.parent.parent/"v2.6/private_motion/challenge-fields"/root.name
    cache.mkdir(parents=True,exist_ok=True)
    signed=cache/(name+".json")
    ticket=[digest(receipt),digest(root/"challenge_regions.toml"),digest(Path(__file__))]
    if signed.exists():
        previous=json.loads(signed.read_text())
        if previous["ticket"]!=ticket:
            raise ValueError("Changed independently frozen challenge field")
        return name,previous["result"]
    center=(reg["ra"],reg["dec"])
    data,xy,t,sigma=detection_arrays(path,center,cfg)
    if len(data)<3:
        return name,None
    cov=projected_covariance(data.ra_deg,data.dec_deg,center,native_covariance(sigma))
    survey=data.survey.to_numpy();exp=data.exposure_id.to_numpy()
    base=[np.asarray(track,dtype=int) for track in static_tracks(xy,exp,1000.,sky_center=center)]
    found,audit=generate(xy,t,cov,survey,exp)
    moved=xy.copy();moved[survey=="SDSS",0]+=7000.
    shifted,_=generate(moved,t,cov,survey,exp)
    # Only now open truth PM. The algorithm above receives solely positions,
    # time, covariance, survey and physical exposure identity.
    gaia=pd.read_csv(path/"validation/gaia.csv",dtype={"source_id":str})
    labels,g=gaia_labels(data,xy,t,sigma,gaia,center,cfg)
    result={}
    for j,row in g.iterrows():
        indices=np.flatnonzero(labels==j)
        if not len(indices) or len(np.unique(survey[indices]))<2:
            continue
        def matched(tracks):
            for tr in tracks:
                if np.all(labels[tr]==j) and len(set(survey[tr]))==2 and len(tr)>=.7*len(indices):
                    return True
            return False
        result[str(row.source_id)]=dict(n=len(indices),motion=float(np.hypot(row.pmra,row.pmdec)),
              static=matched(base),rescue=matched(found),parallax=float(row.parallax),magnitude=float(row.phot_g_mean_mag))
    completed=dict(result=result,audit=audit,control_tracks=len(shifted),tracks=len(found))
    save_json(signed,dict(ticket=ticket,result=completed))
    return name,completed


def run(base):
    results=[]
    for root in sorted((base/"v0.2-challenge").glob("*/")):
        if not (root/"challenge_regions.toml").exists():
            continue
        config=tomllib.loads((root/"challenge_regions.toml").read_text())
        path=root/"validation/challenge_targets.csv"
        binding=json.loads((root/"run_manifest.json").read_text())["stages"]["prepare-challenge"][-1]
        for f in (path,root/"challenge_regions.toml"):
            if digest(f)!=binding["outputs"][str(f.relative_to(root))]:
                raise ValueError("Changed frozen challenge")
        targets=pd.read_csv(path,dtype={"source_id":str}).set_index("region")
        tasks=[(root,k,config["regions"][k],config) for k in targets.index]
        with ProcessPoolExecutor(max_workers=min(8,int(os.environ["SLURM_CPUS_PER_TASK"]))) as pool:
            for k,record in pool.map(one,tasks):
                target=targets.loc[k]
                row=dict(frozen_source=target.source_id,split=target.split,bin_low=target.bin_low,bin_high=target.bin_high,
                         measured=record is not None)
                if record is not None:
                    row.update(**record["audit"],control_tracks=record["control_tracks"],tracks=record["tracks"])
                    chosen=record["result"].get(target.source_id)
                    if chosen:
                        row.update(chosen)
                results.append(row)
    if not results:
        raise ValueError("Missing registered challenge cones")
    frame=pd.DataFrame(results)
    folder=base/"v2.6/private_motion"
    folder.mkdir(exist_ok=True)
    frame.to_parquet(folder/"challenge.parquet",index=False)
    groups=[]
    for (lo,hi,s),part in frame.groupby(["bin_low","bin_high","split"]):
        groups.append(dict(lo=lo,hi=hi,split=s,frozen=len(part),measured=int(part.measured.sum()),
               eligible=int(part.motion.notna().sum()),static=int(part.static.fillna(False).sum()),
               motion=int(part.rescue.fillna(False).sum()),seed_limit=int(part.seed_limit.fillna(False).sum()),
               shifted_candidates=int(part.control_tracks.sum())))
    save_json(base/"v2.6/public/v26_motion_challenge_summary.json",dict(bins=groups,vmax=VMAX,
        scope="Targeted existing Gaia challenge cones. Ground-only generation, held early run, three separated epochs. Eligible requires available unique ground members in both surveys. No footprint prevalence inference."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
