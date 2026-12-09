"""Produce an incremental shape-neutral candidate catalogue in registered pilot cores."""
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
from .astrometry import project, unproject, years
from .continuous_reference import verify_directory
from .coordinate_metric import (fit_vector_motion, native_covariance, projected_covariance,
                                reference_covariance)
from .exposure_catalogues import coordinates, inside
from .full_coordinate_catalogue import member_key
from .full_coordinate_sources import component_map, reference_context, write_rows
from .full_reference_run import local_support
from .io import digest, save_json
from .paper_readout_v25 import BASELINE, CLOSURE
from .pilot_production import make_tracks
from .precision_v03 import calibration_groups
from .selection_semantics import morphology_state, survey_shapes, time_exit
from .standard_motion import icrs_motion

GATE=1000.


def neighbors(entry, entries):
    e=entry["spec"]
    a=np.mean(e["ra"])
    width=np.ptp(e["ra"])*.5
    for item in entries:
        spec=item["spec"]
        delta=abs((np.mean(spec["ra"])-a+180)%360-180)
        if (delta<=width+np.ptp(spec["ra"])*.5+.3
                and spec["dec"][0]<=e["dec"][1]+.3 and spec["dec"][1]>=e["dec"][0]-.3):
            yield item["core"]


def prior_claims(root, adjacent):
    taken=set()
    for label in adjacent:
        index=root/"catalogue/index"/label
        path=index/"claims.parquet"
        proof=index/"private_index_receipt.json"
        if digest(path)!=json.loads(proof.read_text())["files"][path.name]:
            raise ValueError("Changed baseline physical claim")
        taken.update(pd.read_parquet(path,columns=["detection_id"]).detection_id)
    return taken


def component_candidates(frame, fitting, spec, graph_path, *, native_modes=False, cached_finite=None, dispatch=None):
    center,solution,names,draws,signature=reference_context(str(graph_path))
    support,_=local_support(frame.ra_deg,frame.dec_deg,center,frame["group"].to_numpy(),names,draws)
    xy=project(frame.ra_deg,frame.dec_deg,center)
    group=frame["group"].to_numpy()
    offsets=np.stack([solution[g][0] for g in group])
    fixed=xy-offsets
    angle=unproject(fixed,center)
    units=coordinates(angle[:,0],angle[:,1])
    tree=cKDTree(units)
    limit=2*np.sin(np.deg2rad(GATE/3600000.)/2)
    nights=np.floor(frame.observation_time).to_numpy()
    raw_err=frame[["sigma_east_mas","sigma_north_mas"]].to_numpy()
    sigma=projected_covariance(frame.ra_deg,frame.dec_deg,center,native_covariance(raw_err,50.))
    time=years(frame.observation_time)
    index=frame.detection_id.to_numpy()
    point=frame.morphology.to_numpy(float)
    survey=frame.survey.to_numpy()
    exp=frame.exposure_id.to_numpy()
    tracks=make_tracks(fixed,exp,np.ones(len(frame),bool),GATE,sky_center=center)

    def evaluate(selected):
        for ix in selected:
            if not inside(*unproject(np.median(fixed[ix],axis=0),center)[0],spec):
                continue
            pre=ix[support[ix]]
            preliminary=unproject(np.median(fixed[ix],axis=0),center)[0]
            row=dict(position_deg=preliminary,reference_epoch=None,pm_solution_mode="no_solution",
                     v24_recommended=False,detection_ids=index[ix].tolist(),component=signature,
                     morphology=morphology_state(point[ix]),
                     status="no_reference" if not len(pre) else "time_rank",
                     quality_flags=[],astrometric_support=int(len(pre)),covariance=None,
                     pm_icrs_masyr=None,association_risk=None)
            # Conservative local competition: an unused alternative in an exposure
            # can change the same track, including a v2.4-reserved detection.
            adjacent=tree.query_ball_point(units[ix],limit)
            alternatives=set(j for hits in adjacent for j in hits)-set(ix)
            competing=any(exp[j] in exp[ix] or fitting[j] for j in alternatives)
            if competing:row.update(status="association_ambiguous",association_risk=True)
            if native_modes:
                shapes = survey_shapes(survey[pre],point[pre])
                row.update(shapes)
                row["morphology"] = shapes["nsc_class_star"]
                exit_status = time_exit(survey[pre],exp[pre],time[pre],allow_sdss_only=True)
                if exit_status and not competing:
                    row["status"] = exit_status
            else:
                exit_status = len(pre)<2 or np.ptp(time[pre])<=0 or np.all(survey[pre]=="SDSS")
            if competing or exit_status:
                yield row
                continue
            # Any eligible detection claimed by v2.4 belongs to the frozen blind
            # product. A neighbouring alternative cannot silently steal it.
            if np.any(fitting[pre]):
                row.update(status="v24_claim_conflict",association_risk=True)
                yield row
                continue
            if cached_finite:
                key = member_key(index[pre].tolist())
                if key in cached_finite:
                    previous = cached_finite[key]
                    if previous["component"] != signature or previous["detection_ids"] != index[pre].tolist():
                        raise ValueError("Changed graph or ordering of frozen fitted members")
                    flags = [k for k in previous["quality_flags"] if k != "extended_or_unknown_shape"]
                    if not row["morphology"]["valid_only_pass"]:
                        flags.append("extended_or_unknown_shape")
                    yield dict(previous, **shapes, morphology=row["morphology"], quality_flags=flags)
                    continue
            row["time_baseline_yr"]=float(np.ptp(time[pre]))
            try:
                model=fit_vector_motion(fixed[pre],time[pre],sigma[pre],2015.5)
            except np.linalg.LinAlgError:
                row.update(status="numerical_time_rank",quality_flags=["unresolved_state_at_reference_epoch"])
                yield row
                continue
            covariance,_=reference_covariance(model.influence,np.stack([solution[g][1] for g in group[pre]],axis=1))
            total_covariance=model.cov+covariance
            if not np.isfinite(total_covariance).all() or not np.isfinite(model.coeff).all():
                row.update(status="nonfinite_state",quality_flags=["unresolved_state_at_reference_epoch"])
                yield row
                continue
            state=icrs_motion(model.coeff[0],model.coeff[1],center,total_covariance)
            if min(np.linalg.eigvalsh(state["covariance"]))<=0:
                row.update(status="numerical_covariance",quality_flags=["unresolved_state_at_reference_epoch"])
                yield row
                continue
            if not inside(*state["position_deg"],spec):
                row.update(status="cross_owner_deferred")
                yield row
                continue
            two_surveys=len(set(survey[pre]))==2
            mode=("joint_multi_epoch" if len(pre)>2 else "joint_two_epoch") if two_surveys else "nsc_only"
            if native_modes and np.all(survey[pre]=="SDSS"):
                mode = "sdss_only"
            residual=np.sqrt(np.einsum("ni,nij,nj->n",model.residual,np.linalg.inv(sigma[pre]),model.residual))
            flags=[]
            if len(pre)==2:flags.append("zero_residual_dof")
            if max(state["pm_error_masyr"])>10:flags.append("large_formal_error")
            if np.quantile(residual,.68)>3:flags.append("large_residual")
            if not row["morphology"]["valid_only_pass"]:flags.append("extended_or_unknown_shape")
            real_nights=int(len(set(nights[pre])))
            if real_nights<2:flags.append("single_tt_day")
            row.update(**{key:state[key] for key in ("position_deg","pm_icrs_masyr","covariance","pm_error_masyr")},
                       status="finite_candidate",association_risk=False,reference_epoch=2015.5,
                       pm_solution_mode=mode,independent_tt_days=real_nights,time_baseline_yr=model.span,
                       residual_dof=2*len(pre)-4,normalized_residual_p68=float(np.quantile(residual,.68)),
                       quality_flags=flags,detection_ids=index[pre].tolist(),robust_weight=model.weight,
                       physical_groups=group[pre].tolist())
            yield row

    if dispatch is None:
        yield from evaluate(tracks)
    else:
        yield from dispatch(evaluate, tracks)


def core(task):
    root,output,entry,adjacent=task
    label=entry["core"];source=Path(entry["source"])
    folder=output/"private_incremental"
    folder.mkdir(parents=True,exist_ok=True)
    table=folder/f"{label}.json.gz";receipt=folder/f"{label}.json"
    ticket=dict(closure=CLOSURE,source=entry["source_receipt_sha256"],
                implementation=digest(Path(__file__)))
    if receipt.is_file():
        proof=json.loads(receipt.read_text())
        # Earlier complete cores already required positive finite ICRS covariance.
        previous=[dict(ticket,implementation=s) for s in (
            "df03e733e56704c1f4bff846974e1d2617eddd3a48d0122c62cec96abdab2d38",
            "5dd1cd1ba85678f923a132532c32e7ba505b6133ed092fe14aebb32be382f81b",
            "e8654f6cc868c7591fc4c3a89f14c5b1b172a8ee8ebad83ad399b47c4d59e9b6")]
        if proof["ticket"] not in [ticket,*previous] or digest(table)!=proof["sha256"]:
            raise ValueError("Changed incremental pilot receipt")
        return proof
    if digest(verify_directory(source,("detections.csv",)))!=ticket["source"]:
        raise ValueError("Changed measurement input")
    data=pd.read_csv(source/"detections.csv",low_memory=False)
    if data.detection_id.duplicated().any():raise ValueError("Duplicate normalized detection")
    valid=physical_candidates(data)
    data=data.loc[valid].reset_index(drop=True)
    data["group"]=calibration_groups(data)
    mapping,_=component_map(str(root))
    comp=mapping.reindex(data["group"]).fillna(-1).to_numpy(int)
    base_claims=prior_claims(root,adjacent)
    fitting=data.detection_id.isin(base_claims).to_numpy()
    rows=[]
    for c in sorted(set(comp[comp>=0])):
        subset=comp==c
        p=root/"reference"/f"component-{c:04d}"/"private_c0_unfiltered.npz"
        for row in component_candidates(data.loc[subset].reset_index(drop=True),fitting[subset],entry["spec"],p):
            row["candidate_member_sha256"]=member_key(row["detection_ids"])
            rows.append(row)
    write_rows(table,rows)
    mode=Counter(x["pm_solution_mode"] for x in rows)
    exits=Counter(x["status"] for x in rows)
    shape=Counter(x["morphology"]["state"] for x in rows if x["status"]=="finite_candidate")
    proof=dict(ticket=ticket,sha256=digest(table),qualified_detections=len(data),
               qualified_without_component=int((comp<0).sum()), modes=dict(mode), exit_counts=dict(exits), finite_shapes=dict(shape))
    save_json(receipt,proof)
    return proof


def run(base, output, workers, stripe82=False):
    root=base/"joint"
    if digest(root/"catalogue/v22_catalogue_ownership_summary.json")!=CLOSURE:
        raise ValueError("Wrong science closure")
    registry=root/"registration/private_full_coordinate_plan.json"
    entries=json.loads(registry.read_text())["cores"]
    available=entries
    if stripe82:
        available=[e for e in entries if abs(np.mean(e["spec"]["dec"]))<=1.1 and
                   abs((np.mean(e["spec"]["ra"])+180)%360-180)<=50]
    if len(available)<8:
        raise ValueError("Insufficient registered pilot cores")
    pilot=[available[i] for i in np.linspace(0,len(available)-1,8,dtype=int)]
    start=monotonic()
    cache=output/"stripe82-pilot" if stripe82 else output
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows=list(pool.map(core,[(root,cache,entry,list(neighbors(entry,entries))) for entry in pilot]))
    totals={}
    for name in ("modes","exit_counts","finite_shapes"):
        tally=Counter()
        for row in rows:tally.update(row[name])
        totals[name]=dict(tally)
    if stripe82:
        from .incremental_s82_v25 import validate
        validate(root,cache,output,pilot)
    name="v25_incremental_s82_summary.json" if stripe82 else "v25_incremental_candidates_summary.json"
    save_json(output/"public"/name,dict(baseline=BASELINE,closure_sha256=CLOSURE,
        cores=len(rows),elapsed_seconds=monotonic()-start,**totals,
        qualified_detections=sum(r["qualified_detections"] for r in rows),
        qualified_without_component=sum(r["qualified_without_component"] for r in rows),
        slurm_job=os.environ["SLURM_JOB_ID"],
        scope="Pilot subsets with no morphology gate; fixed 1 arcsec static candidates and conservative member competition. Baseline-claimed observations excluded from incremental finite fits. Candidate counts precede all-source identity reconciliation and external completeness validation."))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("base",type=Path);p.add_argument("output",type=Path)
    p.add_argument("--workers",type=int,default=4)
    p.add_argument("--stripe82",action="store_true")
    a=p.parse_args()
    if not os.getenv("SLURM_JOB_ID") or not 1<=a.workers<=int(os.environ["SLURM_CPUS_PER_TASK"]):
        p.error("Use assigned Slurm CPUs")
    run(a.base,a.output,a.workers,a.stripe82)
