"""Paired estimands with physical-run resampling on the same external objects."""
import numpy as np
import pandas as pd
from .io import save_json


def metrics(x):
    m=np.median(x,axis=0)
    rad=np.linalg.norm(x,axis=1)
    return np.r_[m,1.4826*np.median(abs(x-m),axis=0),np.quantile(rad,.68),np.mean(rad>20)]


def effects(a,b):
    ma=metrics(a)
    mb=metrics(b)
    ratios=np.divide(mb[2:]-ma[2:],ma[2:],out=np.full(4,np.nan),where=ma[2:]!=0)
    return np.r_[abs(mb[:2])-abs(ma[:2]),ratios,mb[-1]-ma[-1]]


def safe(v):
    return [float(x) if np.isfinite(x) else None for x in v]


def report(base,data,registered,filename="v27_robust_validation_summary.json"):
    rows=[]
    data=data.copy()
    data["bin"]=np.floor(data.mag)
    data["instrument_stratum"]=np.select([data.has_decam & data.has_north,data.has_decam,data.has_north],["mixed","DECam_grVR","northern"],default="other")
    data=pd.concat([data,data.assign(instrument_stratum="all")],ignore_index=True)
    for key,f in data.groupby(["external","sample","bin","instrument_stratum"]):
        external,sample,mag,instrument=key
        contrasts=[("C0",m) for m in f.model.unique() if m!="C0"]
        contrasts.extend([("original/base","original/DCR"),("strict/base","strict/DCR"),
                          ("original/base","quality/base"),("quality/base","quality/DCR"),
                          ("quality/base","strict/base"),("quality/DCR","strict/DCR")])
        for baseline,tag in contrasts:
            control=f[f.model.eq(baseline)]
            g=f[f.model.eq(tag)]
            if control.empty or g.empty:
                continue
            joint=g.merge(control,on=["core","slot"],suffixes=("","_0"),validate="one_to_one")
            x=joint[["east_0","north_0"]].to_numpy()
            y=joint[["east","north"]].to_numpy()
            err=joint[["se_e","se_n"]].to_numpy()
            spatial=joint.groupby("core")
            med=spatial[["east","north"]].median().loc[spatial.size().ge(30)]
            rng=np.random.default_rng(270110)
            blocks=list(joint.groupby("run").indices.values())
            intervals=[None,None]
            if len(blocks)>=2 and external:
                draws=[effects(x[i],y[i]) for i in (np.concatenate([blocks[k] for k in rng.integers(0,len(blocks),len(blocks))]) for _ in range(600))]
                intervals=[safe(v) for v in np.nanquantile(draws,[.025,.975],axis=0)]
            complete=joint.measured_colors | joint.chromatic_visits.eq(0)
            std=abs(y[complete]/err[complete])
            published=joint[["external_e","external_n"]].to_numpy()
            valid_ext=np.isfinite(published).all(1)&(published>=0).all(1)&complete.to_numpy()
            combined=abs(y[valid_ext]/np.hypot(err[valid_ext],published[valid_ext]))
            rows.append(dict(baseline=baseline,instrument_stratum=instrument,
                external_error_median=safe(np.median(published[valid_ext],axis=0)) if valid_ext.any() else None,
                coverage_if_independent=(combined<=1).mean(axis=0).tolist() if valid_ext.any() else None,external_origin=bool(external),sample=sample,lower_mag=mag,alternative=tag,
                objects=len(joint),runs=len(blocks),color_supported=int(joint.chromatic_visits.gt(0).sum()),
                measured_color_or_base=int(complete.sum()),base=safe(metrics(x)),alternative_values=safe(metrics(y)),
                effects=safe(effects(x,y)),paired_interval=intervals,
                H_vs_robust_P68=float(joint.h_difference.quantile(.68)),spatial_cells=len(med),
                spatial_abs_median_p90=safe(med.abs().quantile(.9)) if len(med) else None,
                coverage_1sigma=(std<=1).mean(axis=0).tolist() if len(std) else None,
                coverage_2sigma=(std<=2).mean(axis=0).tolist() if len(std) else None))
    save_json(base/"v2.7/public"/filename,dict(registered_pairs=registered,
        metrics=["median_e","median_n","nmad_e","nmad_n","radial_p68","fraction_above20"],
        effects=["abs_zero_change_e","abs_zero_change_n","relative_nmad_e","relative_nmad_n","relative_p68","relative_tail","absolute_tail_change"],
        statistics=rows,uncertainty="Resampling the dominant real SDSS run. For stellar comparisons, coverage is relative to ground-only errors and includes external noise."))
