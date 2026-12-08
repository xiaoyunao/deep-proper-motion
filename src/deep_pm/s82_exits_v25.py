"""Audit HLC dark-target measurement opportunity before blind selection."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path
from time import monotonic

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from .allband_qso import physical_candidates
from .astrometry import years
from .continuous_reference import verify_directory
from .exposure_catalogues import coordinates, inside
from .full_coordinate_sources import component_map, reference_context
from .full_reference_run import local_support
from .io import digest, save_json
from .paper_readout_v25 import BASELINE, CLOSURE, verified
from .precision_v03 import calibration_groups
from .selection_semantics import morphology_state

RAD = 180*3600/np.pi
LIMIT = 1.
MARGIN = .3


def opposite_epoch_hits(targets, ra, dec, epoch):
    # Search all geometric possibilities inside the exact epoch-dependent bound.
    if not len(ra):
        return np.empty(0,int), np.empty(0,int), np.empty(0,float)
    dt = epoch - 2015.5
    ra0, dec0 = targets.ra.to_numpy(),targets.dec.to_numpy()
    east,north = targets.pm_e.to_numpy(),targets.pm_n.to_numpy()
    maximum = np.hypot(east,north).max()*np.max(abs(dt))/1000.
    sky = coordinates(ra,dec)
    tree = cKDTree(sky)
    radial = 2*np.sin((maximum+LIMIT+MARGIN)/(2*RAD))
    near = tree.query_ball_point(coordinates(ra0,dec0),radial)
    source = np.repeat(np.arange(len(targets)),[len(i) for i in near])
    if not len(source):
        return source, np.empty(0,int),np.empty(0,float)
    index = np.concatenate(near).astype(int)
    moved_ra=ra0[source]+east[source]*dt[index]/(3600000*np.cos(np.deg2rad(dec0[source])))
    moved_dec=dec0[source]+north[source]*dt[index]/3600000
    chord=np.linalg.norm(sky[index]-coordinates(moved_ra,moved_dec),axis=1)
    sep=2*np.arcsin(chord/2)*RAD
    keep=sep<=LIMIT+MARGIN
    return source[keep],index[keep],sep[keep]


def matches(targets, data, exposure, raw=False):
    if not len(data):
        return pd.DataFrame(columns=["target","index","sep","exposure","unique"])
    a,b,sep=opposite_epoch_hits(targets,data.ra_deg.to_numpy(),data.dec_deg.to_numpy(),
                                years(data.observation_time.to_numpy()))
    frame=pd.DataFrame(dict(target=a,index=b,sep=sep,exposure=exposure[b]))
    frame=frame.sort_values(["target","exposure","sep"])
    frame["unique"]=False
    for _,ix in frame.groupby(["target","exposure"],sort=False).indices.items():
        first=ix[0]
        if len(ix)==1 or frame.sep.iloc[ix[1]]-frame.sep.iloc[first]>MARGIN:
            frame.iloc[first,frame.columns.get_loc("unique")]=True
    if raw:
        return frame.loc[frame.sep<=LIMIT]
    unique=frame.unique & frame.sep.le(LIMIT)
    competitor=frame.loc[unique,"index"].duplicated(keep=False)
    frame.loc[competitor.index[competitor.to_numpy()],"unique"]=False
    return frame


def one(task):
    root, output, entry, targets, signature = task
    source=Path(entry["source"])
    target=output/"private_s82_exit"/(entry["core"]+".parquet")
    target.parent.mkdir(parents=True,exist_ok=True)
    proof=target.with_suffix(".json")
    binding=dict(closure=CLOSURE, pairs=signature, source=entry["source_receipt_sha256"],
                 implementation=digest(Path(__file__)))
    if proof.is_file():
        receipt=json.loads(proof.read_text())
        if receipt["binding"]!=binding or digest(target)!=receipt["sha256"]:
            raise ValueError("Changed source exit evidence")
        return target
    if digest(verify_directory(source,("detections.csv",)))!=entry["source_receipt_sha256"]:
        raise ValueError("Changed HLC candidate input")
    cols=["ra_deg","dec_deg","observation_time","survey","exposure_id","detector_id","band",
          "magnitude","magnitude_error","morphology","quality_flags","sigma_east_mas","sigma_north_mas"]
    data=pd.read_csv(source/"detections.csv",usecols=cols,low_memory=False)
    good=np.isfinite(data[["ra_deg","dec_deg","observation_time"]]).all(axis=1)
    data=data.loc[good].reset_index(drop=True)
    h=matches(targets,data,data.exposure_id.to_numpy())
    index=h["index"].to_numpy(int)
    candidates=data.iloc[index].copy().reset_index(drop=True)
    keys=calibration_groups(candidates)
    comp,_=component_map(str(root))
    membership=comp.reindex(keys).fillna(-1).to_numpy(int)
    supported=np.zeros(len(candidates),bool)
    for number in np.unique(membership[membership>=0]):
        chosen=membership==number
        center,_,names,draws,_=reference_context(str(root/"reference"/f"component-{number:04d}"/"private_c0_unfiltered.npz"))
        supported[chosen],_=local_support(candidates.ra_deg[chosen],candidates.dec_deg[chosen],center,keys[chosen],names,draws)
    h["quality"]=physical_candidates(candidates)
    h["supported"]=supported
    h["component"]=membership
    early=candidates.survey.eq("SDSS").to_numpy()
    h["early"]=early
    h["r"]=candidates.band.eq("r").to_numpy()
    h["time"]=years(candidates.observation_time)
    h["morphology"]=candidates.morphology.to_numpy()
    raw_search_known=False
    raw_early=set()
    if (source/"sdss.csv").is_file():
        try:
            verify_directory(source,("sdss.csv",))
        except ValueError:
            pass
        else:
            raw=pd.read_csv(source/"sdss.csv",usecols=lambda n:n.lower() in {"ra","dec","tai_r","run"}).rename(columns=str.lower)
            if {"ra","dec","tai_r","run"}.issubset(raw):
                from astropy.time import Time
                valid=np.isfinite(raw[["ra","dec","tai_r"]]).all(axis=1)&raw.tai_r.gt(0)
                raw=raw.loc[valid].reset_index(drop=True)
                raw["observation_time"]=Time(raw.tai_r.to_numpy()/86400.,format="mjd",scale="tai").tt.mjd
                raw=raw.rename(columns={"ra":"ra_deg","dec":"dec_deg"})
                raw_early=set(matches(targets,raw,raw.run.to_numpy(),True).target)
                raw_search_known=True
    states=h.groupby("target",sort=False).indices
    results=[]
    for i,row in enumerate(targets.itertuples()):
        evidence=h.iloc[states.get(i,[])];within=evidence.loc[evidence.sep.le(LIMIT)]
        quality=within.loc[within.quality]
        unique=quality.loc[quality.unique]
        available=unique.loc[unique.supported]
        obstruction="recovered_v24"
        if not np.isfinite(row.ours_e):
            if not within.loc[~within.early].shape[0]:
                obstruction="no_retrieved_nsc_member_at_epoch"
            elif not within.early.any():
                obstruction=("pre_normalization_sdss_candidate" if i in raw_early else
                             ("no_raw_sdss_candidate" if raw_search_known else "raw_sdss_status_unavailable"))
            elif not quality.early.any() or quality.early.all():
                obstruction="measurement_quality"
            elif not unique.early.any() or unique.early.all():
                obstruction="competing_detection"
            else:
                groups=list(available.groupby("component"))
                both=[g for _,g in groups if g.early.any() and not g.early.all()]
                timed=[g for g in both if np.ptp(g.time)>=5 and np.ptp(g.time[~g.early])>=.6]
                if not both: obstruction="no_common_reference_support"
                elif not timed: obstruction="insufficient_v24_time"
                elif not any(morphology_state(g.morphology[~g.early])["legacy_pass"] for g in timed):
                    obstruction="shape_on_diagnostic_members"
                else: obstruction="joint_measurements_present_blind_exit_unresolved"
        results.append(dict(identity=row.identity, r=row.r, status=obstruction, raw_sdss_known=raw_search_known,
                            raw_sdss_near=i in raw_early, normalized_sdss=int(within.early.sum()),
                            normalized_nsc=int((~within.early).sum()), qualified_sdss=int(quality.early.sum()),
                            qualified_nsc=int((~quality.early).sum()), supported=len(available)))
    draft=target.with_suffix(".tmp")
    pd.DataFrame(results).to_parquet(draft,index=False,compression="zstd")
    draft.replace(target)
    save_json(proof,dict(binding=binding,sha256=digest(target),n=len(targets)))
    return target


def run(baseline, output, workers):
    start=monotonic()
    root=baseline/"joint"
    s82=root/"assessment/s82"
    path=s82/"private_pairs.parquet"
    proof=verified(path,s82/"v24_stripe82_comparison_summary.json","pair_sha256")
    targets=pd.read_parquet(path,columns=["identity","ra","dec","r","in_nominal","time_opportunity","ours_e","pm_e","pm_n"])
    targets=targets.loc[targets.in_nominal & targets.time_opportunity & targets.r.ge(22) & targets.r.lt(23)]
    plan=root/"registration/private_full_coordinate_plan.json"
    binding=json.loads((root/"catalogue/private_closure_binding.json").read_text())
    if binding["plan_sha256"]!=digest(plan):
        raise ValueError("Changed registered HLC footprint")
    tasks=[]
    assigned=np.zeros(len(targets),bool)
    for entry in json.loads(plan.read_text())["cores"]:
        if entry["spec"]["dec"][0]>2.2 or entry["spec"]["dec"][1]<-2.2:continue
        own=inside(targets.ra.to_numpy(),targets.dec.to_numpy(),entry["spec"])
        if np.any(own & assigned):raise ValueError("Two owners for HLC target")
        if np.any(own):
            assigned|=own
            tasks.append((root,output,entry,targets.loc[own].reset_index(drop=True),proof["pair_sha256"]))
    if not assigned.all():raise ValueError("Missing HLC target ownership")
    with ProcessPoolExecutor(max_workers=workers) as pool:
        shards=list(pool.map(one,tasks,chunksize=1))
    result=pd.concat([pd.read_parquet(s) for s in shards],ignore_index=True)
    if len(result)!=len(targets) or result.identity.nunique()!=len(targets):
        raise ValueError("S82 audit population does not close")
    bins={}
    for lo,hi in ((22.,22.5),(22.5,23.)):
        selected=result.loc[result.r.ge(lo)&result.r.lt(hi)]
        counts=Counter(selected.status)
        frozen=proof["magnitude"][f"{lo:g}-{hi:g}"]["matched"]["ours"]
        if len(selected)!=frozen["n"] or counts["recovered_v24"]!=frozen["k"]:
            raise ValueError("Changed frozen HLC recovery denominator")
        bins[f"{lo:g}-{hi:g}"]=dict(parent=len(selected), outcomes=dict(counts))
    save_json(output/"public/v25_s82_dark_evidence_summary.json",dict(baseline=BASELINE,closure_sha256=CLOSURE,
        pair_sha256=proof["pair_sha256"],cores=len(tasks),bins=bins,elapsed_seconds=monotonic()-start,
        slurm_job=os.environ["SLURM_JOB_ID"],
        scope="Signed private HLC control. Position propagated by external HLC PM to each epoch for diagnostic evidence only. Sequential candidate evidence, not a reproduction of the blind track selection and not image-level detection completeness."))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("baseline",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--workers",type=int,default=4)
    a=p.parse_args()
    if not os.getenv("SLURM_JOB_ID") or not 1<=a.workers<=int(os.environ["SLURM_CPUS_PER_TASK"]):
        p.error("Use assigned Slurm CPUs")
    run(a.baseline,a.output,a.workers)
