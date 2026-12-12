"""Condition native centroid residuals on physical group in the adopted reference."""
from pathlib import Path
import os
import numpy as np
import pandas as pd

from .astrometry import project
from .color_design_v26 import observing_geometry
from .color_trial_v26 import colors
from .coordinate_metric import forward_jacobian
from .io import digest, read_summary, save_json
from .production_targets_v27 import context
from .paired_reference_v27 import test_fold
from .unified_selection_v27 import observing_night


def condition_fit(group):
    predictors=["colour_tanz","colour","mag","seeing"]
    responses=["parallel_mas","perpendicular_mas"]
    f=group.dropna(subset=predictors+responses).copy()
    if f.empty:
        return dict(rows=0,status="no_common_support")
    # Fixed effects for field/exposure and broad morphology within this instrument/filter.
    by=["group","shape_class"]
    f=f.loc[f.groupby(by)["reference"].transform("nunique")>=8].copy()
    n=len(f)
    nights=f.night.nunique()
    if n<40 or nights<4:
        return dict(rows=n,nights=nights,status="insufficient_independent_support")
    keys=predictors+responses
    demean=f[keys]-f.groupby(by)[keys].transform("median")
    x=demean[predictors].to_numpy()
    y=demean[responses].to_numpy()
    rms=np.sqrt(np.mean(x*x,axis=0))
    active=rms>1e-7
    if not active.any():
        return dict(rows=n,nights=nights,status="constant_within_observing_group")
    a=x[:,active]/rms[active]
    names=np.array(predictors)[active]
    cond=np.linalg.cond(a)
    if not np.isfinite(cond) or cond>100:
        return dict(rows=n,nights=nights,status="confounded",condition=float(cond) if np.isfinite(cond) else None)
    labels,night=pd.factorize(f.night,sort=True)
    coeffs=[]
    for j in range(2):
        target=y[:,j]
        w=np.ones(n)
        for it in range(6):
            beta=np.linalg.lstsq(a*w[:,None]**.5,target*w**.5,rcond=None)[0]
            residual=target-a@beta
            scale=max(1.,1.4826*np.median(np.abs(residual-np.median(residual))))
            w=np.minimum(1.,1.5*scale/np.maximum(np.abs(residual),1.e-9))
        # Cluster sandwich conditional on within-group centering/estimated weights.
        influence=np.zeros((len(night),len(beta)))
        np.add.at(influence,labels,a*(w*residual)[:,None])
        inv=np.linalg.pinv(a.T@(a*w[:,None]))
        se=np.sqrt(np.maximum(0,np.diag(inv@influence.T@influence@inv)) * len(night)/(len(night)-1))
        coeffs.append({k:dict(value=float(v),night_se=float(e)) for k,v,e in zip(names,beta/rms[active],se/rms[active])})
    return dict(rows=n,nights=nights,groups=f.group.nunique(),references=f.reference.nunique(),
                status="measured",condition=float(cond),parallel=coeffs[0],perpendicular=coeffs[1])


def run(base):
    path=base/"v2.7/paired/visits.parquet"
    original=read_summary(base/"v2.7/public/v27_reference_trial_intake_summary.json")
    if digest(path)!=original["visit_sha"]:
        raise ValueError("Changed repeat-galaxy sample")
    f=pd.read_parquet(path)
    if f.detection_id.duplicated().any():
        raise ValueError("Duplicate visits")
    groups,models,sha,_=context(base)
    f=f.loc[f.native_good & f.time_scale.eq("TT")].copy()
    f["catalog_colour"]=colors(f)
    f["night"]=observing_night(f)
    f=f.loc[f.night.notna() & f.group.isin(groups)].copy()
    f["component_now"]=f.group.map(lambda g:groups[g][0])
    f["fold"]=f.night.map(test_fold)
    out=[]
    for component,g in f.groupby("component_now"):
        g=g.reset_index(drop=True)
        m=models[component]
        idx=[groups[k][1] for k in g.group]
        xy=project(g.ra_deg,g.dec_deg,m[0])-m[2][idx]
        # Reference positions use only the other nights of each galaxy.
        training=g.fold.ne(0).to_numpy()
        coords=pd.DataFrame(xy[training]).groupby(g.reference.to_numpy()[training]).median()
        support=(~training)&g.reference.isin(coords.index).to_numpy()
        if not support.any():
            continue
        d=g.loc[support].reset_index(drop=True)
        diff=xy[support]-coords.loc[d.reference].to_numpy()
        jac=forward_jacobian(d.ra_deg,d.dec_deg,m[0])
        kind,z,_,_=observing_geometry(d,m[0])
        sky=np.linalg.solve(jac,diff[:,:,None])[:,:,0]
        z=np.linalg.solve(jac,z[:,:,None])[:,:,0]
        tan=np.linalg.norm(z,axis=1)
        good=(tan>1e-6)&np.isfinite(tan)
        unit=np.divide(z,tan[:,None],out=np.full_like(z,np.nan),where=good[:,None])
        d["kind"]=kind
        d["parallel_mas"]=(sky*unit).sum(1)
        d["perpendicular_mas"]=sky[:,1]*unit[:,0]-sky[:,0]*unit[:,1]
        d["colour"]=d.catalog_colour
        d["colour_tanz"]=d.colour*tan
        d["mag"]=d.magnitude.where(d.magnitude.between(12,30))
        d["seeing"]=d.fwhm.where(d.fwhm.between(.3,5))
        d["shape_class"]=np.select([d.morphology.lt(.2),d.morphology.ge(.8)],["extended","point"],"intermediate_or_missing")
        out.append(d.loc[good])
    all_rows=pd.concat(out,ignore_index=True)
    output=base/"v2.8/residuals"
    output.mkdir(exist_ok=True)
    all_rows.to_parquet(output/"private_matched_conditions.parquet",index=False)
    results=[]
    for (kind,held),g in all_rows.groupby(["kind","is_holdout"]):
        results.append(dict(kind=kind,independent_identity=bool(held),available_visits=len(g),**condition_fit(g)))
    save_json(output/"conditions.json",dict(reference=sha,input_sha=original["visit_sha"],rows=results,
              scope="Repeat-galaxy centroids on the adopted frame. Other physical nights predict held visits. Coefficients in native east/north zenith basis, conditioned within group and morphology. Single-band magnitude is observed. Held identities and training identities separate; positional evidence alone does not change the PM model."))


if __name__=="__main__":
    if not os.environ.get("SLURM_JOB_ID"):
        raise SystemExit("Use NERSC Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")

