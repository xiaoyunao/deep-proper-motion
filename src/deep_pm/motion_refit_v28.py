"""Refit changed, uncontested ground memberships and predict an unseen physical year."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import json
import os

import numpy as np
import pandas as pd

from .astrometry import project, years
from .coordinate_metric import design_matrix, fit_vector_motion, native_covariance, projected_covariance
from .full_coordinate_catalogue import member_key
from .production_motion_v27 import visit_key
from .production_targets_v27 import physical_groups, fit_row, owner_index, indexed_owner
from .unified_selection_v27 import native_quality, observing_night, photometric_visits, source_photometry


def held_innovation(model,train,valid,xy,time,cov,group_index,draw):
    """Shared reference error cancels for an identical perturbation of both epochs."""
    responses=np.einsum("pni,ndi->dp",model.influence,draw[group_index[train]])
    design=design_matrix(time[valid],model.epoch)
    delta=xy[valid]-model.predict(time[valid])
    err=cov[valid]+design@model.cov@design.transpose(0,2,1)
    dr=draw[group_index[valid]]-np.einsum("nip,dp->ndi",design,responses)
    dr-=dr.mean(axis=1,keepdims=True)
    err+=dr.transpose(0,2,1)@dr/(dr.shape[1]-1)
    return np.einsum("ni,ni->n",delta,np.linalg.solve(err,delta[:,:,None])[:,:,0])


def assess(base,f,sdss,context,policy,seal):
    seed,route,trial=f.iloc[0][["seed","route","trial"]]
    f=f.sort_values(["chi2_pred","detection_id"],kind="stable").reset_index(drop=True)
    record=dict(seed=seed,route=route,trial=trial,visits=len(f),origins=f.origin.nunique(),
                prior_count=f.previous_id.nunique(),median_pred=float(f.chi2_pred.median()))
    def fail(reason):
        return dict(record,outcome=reason),None
    if f.trial.nunique()!=1 or f.seed.nunique()!=1:
        raise ValueError("Mixed independent trajectory claims")
    # Reject indistinguishable same-exposure objects, including different detector IDs.
    shared=f.duplicated(["survey","exposure_id"],keep=False)
    if shared.any():
        for _,g in f[shared].groupby(["survey","exposure_id"]):
            if g.chi2_pred.iloc[1]-g.chi2_pred.iloc[0]<9:
                return fail("competing_same_exposure")
        f=f.drop_duplicates(["survey","exposure_id"]).reset_index(drop=True)
    visit=[visit_key(r.survey,r.detection_id,r.exposure_id,r.detector_id) for r in f.itertuples()]
    if len(set(visit))!=len(visit):
        return fail("competing_archive_identity")
    if trial=="actual" and route not in ("gaia_seed","gaia_holdout") and seed not in set(f.previous_id):
        return fail("lost_ground_seed_identity")
    owned=f.dropna(subset=["previous_id"]).groupby("previous_id")
    if any(len(g)!=int(g.previous_members.iloc[0]) for _,g in owned):
        return fail("partial_existing_ownership")
    aliases=list(owned.groups)
    if len(aliases)==1 and len(f)==len(owned.get_group(aliases[0])) and trial=="actual":
        return fail("unchanged_membership")
    use=native_quality(f,sdss)
    vi=np.flatnonzero(use)
    if len(vi)<4:
        return fail("insufficient_valid_visits")
    group,_,comp,gi=physical_groups(f,context[0])
    if len(np.unique(comp[vi]))!=1 or comp[vi[0]]<0:
        return fail("reference_support")
    models=context[1]
    m=models[comp[vi[0]]]
    native=f[["sigma_east_mas","sigma_north_mas"]].to_numpy()
    if not np.isfinite(native[vi]).all() or native[vi].min()<=0:
        return fail("invalid_error")
    phot=source_photometry(photometric_visits(f,sdss),np.arange(len(f)),vi)
    mag=phot.pop("select_mag")
    if mag is not None and mag>=23.5:
        return fail("source_magnitude")
    ra,dec=f.ra_deg.to_numpy(),f.dec_deg.to_numpy()
    # Group indices belong to their own component. Rejected visits need no offset.
    xy=project(ra,dec,m[0])
    xy[vi]-=m[2][gi[vi]]
    t=years(f.observation_time)
    yy=np.floor(t).astype(int)
    survey=f.survey.to_numpy()
    record.update(mag=mag,span=float(np.ptp(t[vi])),years=len(set(yy[vi])))
    if len(set(survey[vi]))!=2 or record["years"]<3:
        return fail("independent_time_support")
    # An actual ground proposal must predict a year that contributed no visit
    # to its seed state. This test never fits a motion to the held detections.
    test_years=set(yy[vi])-set(yy[f.previous_id.eq(seed).to_numpy()])
    if not test_years:
        return fail("no_independent_seed_year")
    year=min(test_years,key=lambda y:sha256(("v28:"+str(seed)+":"+str(y)).encode()).digest())
    train,valid=vi[yy[vi]!=year],vi[yy[vi]==year]
    cov=projected_covariance(ra,dec,m[0],native_covariance(native,50.))
    without=projected_covariance(ra,dec,m[0],native_covariance(native,0.))
    try:
        fit=fit_vector_motion(xy[train],t[train],cov[train],2015.5)
        check=held_innovation(fit,train,valid,xy,t,cov,gi,m[3])
        record.update(held_year=int(year),held_n=len(valid),held_chi2_max=float(check.max()))
        if check.max()>9.21:
            return fail("prediction_failed")
        nights=observing_night(f).fillna("").to_numpy()
        state=fit_row(vi,(survey,comp,gi,xy,t,cov,without,yy,nights,group),models)
    except np.linalg.LinAlgError:
        return fail("numerical_rank")
    pm=np.array([state["pm_e"],state["pm_n"]])
    pc=np.array(state["cov4"]).reshape(4,4)[np.ix_([1,3],[1,3])]
    record.update(speed=float(np.linalg.norm(pm)),significance=float(np.sqrt(pm@np.linalg.solve(pc,pm))))
    if not 50<=record["speed"]<=2000 or record["significance"]<5:
        return fail("unconfirmed_speed")
    if route=="gaia_holdout" or trial!="actual":
        return fail("control_pass")
    ids=f.detection_id.tolist()
    key=member_key(ids)
    origin=f.origin.mode().iloc[0]
    target=indexed_owner(state["ra_deg"],state["dec_deg"],owner_index(base/"v2.4/joint"))
    tags=["motion_checked_ground_fit","season_parallax_unmodelled"]
    if state.pop("stabilized_covariance"):
        tags.append("stable_covariance_propagation")
    early=(survey=="SDSS")
    flags=f.quality_flags.astype(str).to_numpy(dtype=object)
    if early.any():
        q=sdss.loc[f.detection_id[early]]
        flags[early]=["%08x:%08x"%(a,b) for a,b in zip(q["flags"],q["flags2"])]
    late=vi[~early[vi]]
    state.update(physical_id=key,fit_member_sha=member_key(f.detection_id.iloc[vi]),origin=origin,owner=target,
          ids=ids,fit_ids=f.detection_id.iloc[vi].tolist(),groups=group[vi].tolist(),
          lineage=["motion:"+str(seed),"route:"+route]+["previous:"+str(v) for v in aliases],
          native_flag_words=flags.tolist(),source_flags=tags,
          has_neighbour_competition=bool(shared.any()),bands=sorted(set(f.band.iloc[vi])),
          instruments=sorted(set(f.instrument.where(~f.survey.eq("SDSS"),"APO").fillna("unknown").iloc[vi])),nsc_span_years=float(np.ptp(t[late])),
          r=mag,reference_epoch=2015.5,policy_sha=policy,adopted_model_sha=context[3],
          source_checkpoint_sha=seal,chromatic_support="base",**phot)
    return dict(record,outcome="eligible_for_global_competition",physical_id=key),state

