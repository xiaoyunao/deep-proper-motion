"""Resolve measured epoch positions of a main source without extrapolating its J2015.5 state."""
from io import BufferedReader
from pathlib import Path

import numpy as np
import pandas as pd

from .astrometry import project,unproject
from .coordinate_metric import forward_jacobian
from .io import digest,read_summary
from .production_targets_v27 import context,physical_groups
from .unified_trial_v27 import CheckedInput,raw_errors


def merge_epoch_copies(frame):
    """Resolve cross-origin copies with the adopted physical tolerances."""
    frame=frame.copy()
    frame["morphology_archive_disagreement"]=False
    shared=frame.detection_id.duplicated(keep=False)
    for _,part in frame.loc[shared].groupby("detection_id"):
        a,d=np.deg2rad(part.ra_deg),np.deg2rad(part.dec_deg)
        unit=np.column_stack((np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)))
        distance=np.rad2deg(np.linalg.norm(np.ptp(unit,axis=0)))*3600000
        if not np.isfinite(distance) or distance>.001 or np.ptp(part.observation_time.to_numpy())*86400>1e-5:
            raise ValueError("Epoch or sky coordinate conflict in archived detection")
        for col in ("survey","band","instrument","exposure_id","detector_id","time_scale"):
            values=part[col].astype("string").str.strip()
            if col in ("survey","band","instrument","time_scale"):
                values=values.str.lower()
            if col=="detector_id":
                values=pd.to_numeric(values,errors="raise")
            if values.nunique(dropna=False)>1:
                raise ValueError("Different physical measurement metadata: "+col)
        for col in ("sigma_east_mas","sigma_north_mas"):
            v=part[col].dropna()
            if len(v) and (len(v)!=len(part) or v.max()-v.min()>.001):
                raise ValueError("Different native uncertainty: "+col)
        if part.morphology.nunique(dropna=False)>1:
            frame.loc[part.index,"morphology"]=np.nan
            frame.loc[part.index,"morphology_archive_disagreement"]=True
    return frame.drop_duplicates("detection_id").reset_index(drop=True)


def observed_epochs(base, members, origins):
    """Return native and C0-corrected positions for exact detection IDs.

    origins are signed acquisition blocks, including adjacent origins recorded
    for a motion amendment. Coordinates refer to the actual stored TT MJD.
    Independent W0 error and the marginal common group covariance are separate.
    """
    groups,models,sha,_=context(base)
    registry=read_summary(base/"v2.4/joint/registration/private_full_coordinate_plan.json")["cores"]
    names=set(origins)
    resolved=[e for e in registry if e["core"] in names]
    if len(resolved)!=len(names):
        raise ValueError("Unknown acquisition origin")
    wanted=set(members)
    if not wanted:
        return pd.DataFrame()
    parts=[]
    fields=["detection_id","survey","exposure_id","detector_id","ra_deg","dec_deg","observation_time",
            "time_scale","sigma_east_mas","sigma_north_mas","band","instrument","morphology"]
    for entry in resolved:
        source=Path(entry["source"])
        marker=source/"run_manifest.json"
        if digest(marker)!=entry["source_receipt_sha256"]:
            raise ValueError("Changed epoch input receipt")
        outputs={k:v for stages in read_summary(marker)["stages"].values() if stages[-1]["state"]=="completed"
                 for k,v in stages[-1]["outputs"].items()}
        checked=CheckedInput(source/"detections.csv")
        with BufferedReader(checked,buffer_size=1024**2) as stream:
            subset=[g.loc[g.detection_id.isin(wanted)].copy() for g in pd.read_csv(stream,usecols=fields,
                    dtype={"exposure_id":str,"detector_id":str},chunksize=150000,low_memory=False)]
        if checked.hash.hexdigest()!=outputs["detections.csv"]:
            raise ValueError("Changed signed epoch data")
        f=pd.concat(subset,ignore_index=True)
        if len(f):
            raw_errors(f,source)
            parts.append(f)
    if not parts:
        raise ValueError("No saved members resolve")
    frame=merge_epoch_copies(pd.concat(parts,ignore_index=True))
    if set(frame.detection_id)!=wanted or frame.detection_id.duplicated().any():
        raise ValueError("Missing or inconsistent detection identity across origins")
    group,_,comp,gi=physical_groups(frame,groups)
    frame["physical_group"]=group
    frame["adopted_reference"]=sha
    for col in ["ra_cal_deg","dec_cal_deg","common_ee_mas2","common_en_mas2","common_nn_mas2"]:
        frame[col]=np.nan
    frame["independent_ee_mas2"]=frame.sigma_east_mas**2+50**2
    frame["independent_nn_mas2"]=frame.sigma_north_mas**2+50**2
    for k,m in enumerate(models):
        ix=np.flatnonzero((comp==k)&np.isfinite(frame.ra_deg+frame.dec_deg))
        if not len(ix):
            continue
        f=frame.iloc[ix]
        xy=project(f.ra_deg,f.dec_deg,m[0])-m[2][gi[ix]]
        ra_dec=unproject(xy,m[0])
        inv=np.linalg.inv(forward_jacobian(ra_dec[:,0],ra_dec[:,1],m[0]))
        common=inv@m[4][gi[ix]]@inv.transpose(0,2,1)
        frame.loc[ix,["ra_cal_deg","dec_cal_deg","common_ee_mas2","common_en_mas2","common_nn_mas2"]]=np.column_stack(
            [ra_dec,common[:,0,0],common[:,0,1],common[:,1,1]])
    return frame.sort_values(["observation_time","detection_id"]).reset_index(drop=True)

