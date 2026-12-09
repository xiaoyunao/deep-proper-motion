"""Predict an entire early scan or late UTC night for held reference galaxies."""
from collections import Counter
from hashlib import sha256
import os
from pathlib import Path

from astropy.time import Time
import numpy as np
import pandas as pd

from .astrometry import project, years
from .coordinate_metric import design_matrix, fit_vector_motion, forward_jacobian, native_covariance
from .held_sky_v26 import calibration
from .io import digest, save_json
from .reference_visits_v26 import read


def predict(xy, time, cov, group_draw, training, target, sky_jacobian):
    """Observed minus predicted; the same reference draw acts on both terms."""
    epoch=time[target]
    model=fit_vector_motion(xy[training],time[training],cov[training],epoch)
    pos=design_matrix([epoch],epoch)[0]
    residual=xy[target]-model.coeff[0]
    correction=np.einsum("pni,ndi->dp",model.influence,group_draw[training])
    delta=group_draw[target]-correction@pos.T
    total=cov[target]+pos@model.cov@pos.T+np.cov(delta,rowvar=False)
    error=sky_jacobian@total@sky_jacobian.T
    observed=sky_jacobian@residual
    return observed,observed/np.sqrt(np.diag(error)),float(observed@np.linalg.solve(error,observed))


def run(base,bucket=0):
    work=base/"v2.6"
    path=work/f"private_galaxy_pm/{bucket}.parquet"
    rec=read(path.with_suffix(".json"))
    parts=sorted((work/f"by-reference/parts/bucket={bucket}").glob("*.parquet"))
    if digest(path)!=rec["sha256"] or [digest(p) for p in parts]!=rec["ticket"]["parts"]:
        raise ValueError("Held-galaxy fits and physical visit inputs differ")
    fits=pd.read_parquet(path,columns=["reference","held","component","visits","r","runs"])
    fits=fits[fits.held].sort_values(["visits","component"],ascending=[False,True]).drop_duplicates("reference")
    fits["hash"]=fits.reference.map(lambda key:sha256(str(key).encode()).hexdigest())
    selected=fits.sort_values("hash").head(4000)
    cols=["reference","component","group","ra_deg","dec_deg","observation_time","sigma_e","sigma_n","survey","exposure_id","detection_id"]
    frame=pd.concat([pd.read_parquet(p,columns=cols) for p in parts],ignore_index=True)
    frame=frame.merge(selected[["reference","component","r","runs"]],on=["reference","component"],validate="many_to_one")
    results=[]
    exits=Counter()
    for component,f in frame.groupby("component"):
        center,names,offset,draw,gcov,sha=calibration(base/f"v2.4/joint/reference/component-{component:04d}/private_c0_unfiltered.npz")
        if sha!=rec["graphs"][str(component)]:
            raise ValueError("Changed shared reference")
        f=f.sort_values(["observation_time","detection_id"]).reset_index(drop=True)
        idx=names.get_indexer(f.group)
        if min(idx)<0:
            raise ValueError("Unknown calibration group")
        jac=forward_jacobian(f.ra_deg,f.dec_deg,center)
        inv=np.linalg.inv(jac)
        keep=np.diagonal(inv@gcov[idx]@inv.transpose(0,2,1),axis1=1,axis2=2).max(axis=1)<=144.
        f=f.loc[keep].reset_index(drop=True)
        idx,jac,inv=idx[keep],jac[keep],inv[keep]
        xy=project(f.ra_deg,f.dec_deg,center)-offset[idx]
        cov=jac@native_covariance(f[["sigma_e","sigma_n"]])@jac.transpose(0,2,1)
        time=years(f.observation_time)
        night=np.floor(Time(f.observation_time.to_numpy(),format="mjd",scale="tt").utc.mjd).astype(int)
        early=f.survey.eq("SDSS").to_numpy()
        exp=f.exposure_id.to_numpy()
        for _,ix in f.groupby("reference").indices.items():
            e=early[ix]
            if not e.any() or e.all():
                raise ValueError("Published joint galaxy lost a supported survey")
            for label,mask in (("early_run",e&(exp[ix]==exp[ix[e][0]])),
                               ("late_utc_night",~e&(night[ix]==night[ix[~e][-1]]))):
                train=~mask
                if train.sum()<3 or np.ptp(time[ix[train]])<.6:
                    exits[label]+=1
                    continue
                target=np.flatnonzero(mask)[mask.sum()//2]
                d,z,m2=predict(xy[ix],time[ix],cov[ix],draw[idx[ix]],train,target,inv[ix[target]])
                results.append((label,f.r.iat[ix[0]],f.runs.iat[ix[0]],*d,*z,m2))
    out=pd.DataFrame(results,columns=["group","r","runs","east","north","ze","zn","m2"])
    stats={}
    for (kind,runs),g in out.groupby(["group",np.where(out.runs.eq(1),"one","multiple")]):
        for name,part in [("all",g),("21-22",g[g.r.between(21,22,inclusive="left")]),("22-23",g[g.r.between(22,23,inclusive="left")])]:
            if part.empty:
                continue
            z=abs(part[["ze","zn"]].to_numpy())
            stats[f"{kind}/{runs}/{name}"]=dict(n=len(part),median_mas=part[["east","north"]].median().tolist(),
                   radial_p68_mas=np.quantile(np.hypot(part.east,part.north),.68),
                   axis_1sigma=(z<=1).mean(axis=0),axis_2sigma=(z<=2).mean(axis=0),
                   ellipse68=float((part.m2<=-2*np.log(.32)).mean()))
    save_json(work/"public/v26_group_prediction_summary.json",dict(bucket=bucket,eligible=len(fits),sample=len(selected),
        unresolved_training=dict(exits),stats=stats,source=rec["sha256"],
        scope="First 4000 held physical IDs by SHA256 in registered bucket zero. Earliest entire SDSS run or last entire NSC UTC night excluded; one chronologically central withheld position per source and split. At least three training visits spanning 0.6 yr. Known identities, calibration-independent held galaxies. Includes target W0 error, conditional training covariance and synchronized reference difference. Position error in mas."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
