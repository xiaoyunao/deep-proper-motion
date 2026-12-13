"""Aggregate matched held-reference residuals for the scientific mechanism figure."""
from pathlib import Path
import os
import numpy as np
import pandas as pd
from .io import digest,save_json


def run(base,destination=None,step=1):
    w=base/"v2.8/residuals"
    src=w/"private_matched_conditions.parquet"
    f=pd.read_parquet(src,columns=["reference","group","kind","shape_class","is_holdout","parallel_mas",
                                   "perpendicular_mas","mag","colour","colour_tanz","night"])
    xe=np.linspace(16.,24.,41)
    ye=np.linspace(-180.,180.,91)
    records=[]
    for kind in ("APO/r","DECam/g","DECam/r","DECam/i"):
        held=f.loc[f.kind.eq(kind)&f.is_holdout].copy()
        held=held.loc[held.groupby(["group","shape_class"]).reference.transform("nunique")>=8]
        reference=held.groupby(["group","shape_class"]).parallel_mas.transform("median")
        y=(held.parallel_mas-reference).to_numpy()
        x=held.mag.to_numpy()
        finite=np.isfinite(x+y)
        x,y=x[finite],y[finite]
        hist,_,_=np.histogram2d(x,y,bins=[xe,ye])
        trend=[]
        for a,b in zip(xe[:-step:step],xe[step::step]):
            part=y[(x>=a)&(x<b)]
            trend.append(dict(n=len(part),quantiles=np.quantile(part,[.16,.50,.84]).tolist() if len(part)>=30 else None))
        records.append(dict(kind=kind,visits=len(x),references=held.loc[finite,"reference"].nunique(),
             groups=held.loc[finite,"group"].nunique(),plotted=int(hist.sum()),hist=hist.astype(int).tolist(),trend=trend))
    save_json(destination or w/"density.json",dict(reference_results=digest(w/"conditions.json"),magnitude_edges=xe,residual_edges=ye,rows=records))


if __name__=="__main__":
    if not os.environ.get("SLURM_JOB_ID"):
        raise SystemExit("Use NERSC Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")

