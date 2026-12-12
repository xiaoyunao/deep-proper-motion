"""Independent reference/run test for the single registered SDSS magnitude direction."""
import hashlib
import os
from pathlib import Path
import numpy as np
import pandas as pd
from .residual_conditions_v28 import condition_fit
from .io import digest,save_json


def run(base):
    w=base/"v2.8/residuals"
    f=pd.read_parquet(w/"private_matched_conditions.parquet",filters=[("kind","=","APO/r")])
    run=f.exposure_id.astype(str)
    fold=run.map({r:int.from_bytes(hashlib.sha256(("v28-mag:"+r).encode()).digest()[:4],"big")%2 for r in run.unique()})
    result={}
    for label,part in (("train",f.loc[~f.is_holdout&fold.eq(0)]),("independent",f.loc[f.is_holdout&fold.eq(1)])):
        measured=condition_fit(part)
        out=dict(fit=measured,input_groups=part.group.nunique(),physical_runs=part.exposure_id.nunique())
        d=part.mag.dropna()
        if len(d): out["observed_r_percentiles"]=d.quantile([.05,.5,.95]).tolist()
        result[label]=out
    def gates(x):
        q=x["fit"]
        if q["status"]!="measured" or q["nights"]<10: return (False,None,False)
        a,b=(q[k]["mag"] for k in ("parallel","perpendicular"))
        lo=abs(a["value"])-1.96*a["night_se"]
        return (lo>0,np.sign(a["value"]),abs(b["value"])<abs(a["value"]))
    train,held=(gates(result[k]) for k in ("train","independent"))
    gate=bool(train[0] and held[0] and train[1]==held[1] and train[2] and held[2])
    if gate:
        a,b=(result["independent"]["fit"][k]["mag"] for k in ("parallel","perpendicular"))
        gate=abs(a["value"])-1.96*a["night_se"]>abs(b["value"])+1.96*b["night_se"]
    save_json(w/"magnitude_direction.json",dict(result=result,physical_direction_supported=bool(gate),
              training_gates=train,independent_gates=held,source=digest(w/"conditions.json"),
              scope="Preregistered single-band magnitude-only displacement along the actual zenith; measurement direction tested on disjoint physical scans and disjoint galaxy identities."))


if __name__=="__main__":
    if not os.environ.get("SLURM_JOB_ID"): raise SystemExit("Use NERSC Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")

