"""Motion-sensitive external stellar comparisons using both fitted and missing opportunities."""
from pathlib import Path
import os
import duckdb
import numpy as np
import pandas as pd
from .io import read_summary,save_json,digest
from .stripe82_comparison_v24 import binomial


def run(b):
    w=b/"v2.8/adoption"
    proof=read_summary(w/"science/readback.json")
    old=b/"v2.7/main-production/closure"
    same=proof.get("all_scientific_rows_identical",False)
    db=duckdb.connect(str(w/"amendments.duckdb"),read_only=True)
    amendments=db.sql("SELECT physical_id,lineage FROM rows").fetchdf().set_index("physical_id")
    assisted={k for k,l in amendments.lineage.items() if "route:gaia_seed" in l}
    ground={k for k,l in amendments.lineage.items() if any(x.startswith("route:") and x!="route:gaia_seed" for x in l)}
    results=[]
    for dataset,mag,pm in (("HLC","r",("pm_e","pm_n")),("GPS1+","rmag",("pmxRA","pmxDE"))):
        previous=old/("private_"+dataset+"_pairs.parquet")
        current=previous if same else w/"science"/("private_"+dataset+".parquet")
        for stage,p in (("old",previous),("adopted",current)):
            f=pd.read_parquet(p,columns=[mag,*pm,"dm_e","dm_n","matched","shifted","ground_id"])
            f["speed"]=np.hypot(f[pm[0]],f[pm[1]])
            f["error"]=np.hypot(f.dm_e,f.dm_n)
            f["consistent"]=f.matched & f.error.le(np.maximum(10.,.15*f.speed))
            f["r_band"]=pd.cut(f[mag],[20,21,22,23,23.5],right=False)
            f["speed_bin"]=pd.cut(f.speed,[0,50,100,300,1000,2000.0001,np.inf],right=False)
            for (m,speed),g in f.groupby(["r_band","speed_bin"],observed=True):
                matched=g.loc[g.matched]
                base=dict(dataset=dataset,stage=stage,magnitude=str(m),reference_speed=str(speed),
                          opportunities=len(g),position_match=binomial(int(g.matched.sum()),len(g)),
                          shifted_position_match=binomial(int(g.shifted.sum()),len(g)),
                          motion_consistent=binomial(int(g.consistent.sum()),len(g)),
                          matched_median_vector_difference=matched[["dm_e","dm_n"]].median().tolist() if len(matched) else None,
                          matched_radial_p68=float(matched.error.quantile(.68)) if len(matched) else None)
                if stage=="adopted":
                    base.update(consistent_amended_ground=int(g.loc[g.consistent].ground_id.isin(ground).sum()),
                                consistent_amended_assisted=int(g.loc[g.consistent].ground_id.isin(assisted).sum()))
                results.append(base)
    save_json(w/"science/faint_motion.json",dict(readback=digest(w/"science/readback.json"),rows=results,
        scope="External source observed r. Speed is the external PM vector norm. Unique matching follows the existing HLC/GPS1+ coordinate/epoch rules. Combined errors and shared SDSS visits limit absolute ground validation. Unknown external speeds are outside the motion-bin denominator. Ground and assisted labels can coexist."))
    db.close()


if __name__=="__main__":
    if not os.environ.get("SLURM_JOB_ID"): raise SystemExit("Use NERSC Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
