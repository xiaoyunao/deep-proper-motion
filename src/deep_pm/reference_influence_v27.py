"""Measured self-reference cross terms for a conditional single-group calibration."""
import os
from pathlib import Path
import numpy as np
import pandas as pd
from .astrometry import years,project
from .color_trial_v26 import registration
from .coordinate_metric import fit_vector_motion,native_covariance,projected_covariance
from .held_sky_v26 import calibration
from .io import digest,save_json
from .policy_pilot_v27 import order
from .reference_visits_v26 import read
from .standard_motion import icrs_motion


def run(base):
    root=base/"v2.4/joint"
    chosen=sorted(registration(read(root/"registration/private_full_coordinate_plan.json")["cores"]),key=lambda e:order(e["core"]))[:16]
    pieces=[]
    for entry in chosen:
        path=base/"v2.6/visits"/(entry["core"]+".parquet")
        r=read(path.with_suffix(".json"))
        if r["rows"]:
            if digest(path)!=r["sha256"]:
                raise ValueError("Changed physical visit sample")
            f=pd.read_parquet(path)
            pieces.append(f[~f.is_holdout & f.component.eq(0)])
    f=pd.concat(pieces,ignore_index=True)
    n=f.groupby("reference")["group"].transform("nunique")
    f=f.loc[n>=2].reset_index(drop=True)
    group=f[f.survey.eq("SDSS")].groupby("group").reference.nunique().idxmax()
    used=f.reference[f["group"].eq(group)].unique()
    f=f[f.reference.isin(used)].reset_index(drop=True)
    center,names,b,delta,_,graph=calibration(root/"reference/component-0000/private_c0_unfiltered.npz")
    gids=names.get_indexer(f["group"])
    if min(gids)<0 or f.detection_id.duplicated().any():
        raise ValueError("Unregistered or repeated physical observation")
    same=f["group"].eq(group).to_numpy()
    xy=project(f.ra_deg,f.dec_deg,center)-b[gids]
    cov=projected_covariance(f.ra_deg,f.dec_deg,center,native_covariance(f[["sigma_e","sigma_n"]].to_numpy()))
    w=np.linalg.inv(cov)
    norm=np.zeros((2,2))
    rhs=np.zeros_like(w)
    parts=list(f.groupby("reference").indices.values())
    for ix in parts:
        wg=w[ix[same[ix]]].sum(axis=0)
        norm+=wg-wg@np.linalg.solve(w[ix].sum(0),wg)
        rhs[ix]=(same[ix,None,None]*np.eye(2)-wg@np.linalg.inv(w[ix].sum(0)))@w[ix]
    G=np.linalg.inv(norm)@rhs
    var=np.einsum("nij,njk,nlk->il",G,cov,G)
    np.testing.assert_allclose(var,np.linalg.inv(norm),rtol=1e-9,atol=1e-8)
    shifts=[];crosses=[];replay=[];zero=[]
    rng=np.random.default_rng(270110)
    offsets=np.einsum("nij,dnj->dni",np.linalg.cholesky(cov),rng.normal(size=(48,len(f),2)))
    dz=np.einsum("nij,dnj->di",G,offsets)
    for ix in parts:
        t=years(f.observation_time.iloc[ix])
        if np.ptp(t)<=0:
            continue
        m=fit_vector_motion(xy[ix],t,cov[ix],2015.5)
        j=icrs_motion(m.coeff[0],m.coeff[1],center)["state_jacobian"][[1,3]]
        h=np.einsum("ip,pnj->inj",j,m.influence)
        k=h[:,same[ix],:].sum(axis=1)
        cross=np.einsum("ani,nij,nbj->ab",h,cov[ix],G[ix])
        adjust=cross@k.T+k@cross.T
        naive=np.einsum("ani,nij,bnj->ab",h,cov[ix],h)+k@var@k.T
        corrected=naive-adjust
        if np.linalg.eigvalsh(corrected).min() < -1e-8:
            raise ValueError("Nonpositive self-reference covariance")
        direct=np.einsum("ani,dni->da",h,offsets[:,ix]-same[ix][None,:,None]*dz[:,None])
        indirect=np.einsum("ani,dni->da",h,offsets[:,ix])-dz@k.T
        replay.append(np.max(abs(direct-indirect)))
        crosses.append(np.diag(corrected)/np.diag(naive))
        # Correct input is the signed archive displacement. Replacing the
        # displacement by zero must reproduce the original estimator exactly.
        g=gids[ix]
        zero.append(np.linalg.norm(np.einsum("ani,ni->a",h,np.zeros_like(b[g]))))
        shifts.append(np.linalg.norm(np.einsum("ani,ni->a",h,b[g])))
    save_json(base/"v2.7/public/v27_self_reference_summary.json",dict(graph=graph,groups_varied=1,
        training_objects=len(parts),measured_objects=len(shifts),observations=len(f),draws=48,
        conditional_pm_variance_ratio_p16_p50_p84=np.quantile(crosses,[.16,.5,.84],axis=0),
        draw_identity_max_masyr=max(replay),zero_response_max_masyr=max(zero),
        false_shift_from_subtracting_point_p50_p90_masyr=np.quantile(shifts,[.5,.9]),
        scope="Fixed surrounding group offsets, largest-supported early physical group in the registered 16 origins; Gaussian calibration linearization and frozen target influence. Full-component cross terms require all coupled groups."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
