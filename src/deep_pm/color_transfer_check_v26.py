"""Exercise the full target/draw path on one preregistered origin before the wide run."""
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from .color_pm_v26 import one
from .io import digest, save_json
from .paper_readout_v25 import verified
from .reference_visits_v26 import read


def run(base, archive):
    if not (archive/"photoObj").is_dir():
        raise ValueError("Missing SDSS single-scan photometry")
    os.environ["DPM_SDSS_SAS"]=str(archive)
    stage=base/"v2.6"
    private=stage/"private_colour_draw_check"
    root=base/"v2.4/joint"
    proof=read(stage/"public/v26_colour_draw_check_summary.json")
    folder=private/"v2.6/private_colour"
    inputs=[]
    for comp,c in proof["components"].items():
        if c["dcr_status"]!="fit":
            continue
        path=folder/("component-"+comp+".npz")
        with np.load(path) as d:
            if str(d["graph"])!=c["graph"] or len(d["beta_draw_delta"])!=48:
                raise ValueError("Wrong pilot reference draws")
        inputs.append(dict(component=int(comp),graph=c["graph"],status="fit",solution=digest(path)))
    pub=private/"v2.6/public"
    pub.mkdir(exist_ok=True)
    metadata=dict(groups=inputs,scope="Numerical test of the bounded real-input pilot")
    save_json(pub/"v26_colour_geometry_summary.json",metadata)
    (folder/"pm").mkdir(exist_ok=True)
    e=read(root/"registration/private_full_coordinate_plan.json")["cores"][:proof["origins"]]
    q=root/"assessment/qso/private_final_spectral_pairing.parquet"
    verified(q,q.with_name("v24_spectral_pairing_summary.json"),"private_pair_sha256")
    pairs=pd.read_parquet(q,columns=["reference_r","slot","core"]).dropna()
    pairs=pairs[pairs.reference_r.between(21,23,inclusive="left")]
    by=pairs.groupby("core")
    entry=next(x for x in e if x["core"] in by.groups)
    fixed={int(r.slot):[("QSO",r.reference_r,0.,0.)] for r in by.get_group(entry["core"]).itertuples()}
    spectral_parent=len(fixed)
    one((private,entry,fixed))
    path=folder/"pm"/(entry["core"]+".parquet")
    df=pd.read_parquet(path)
    if not len(df) or not np.isfinite(df[["e0","n0","e1","n1"]].to_numpy()).all():
        raise ValueError("No verified finite science states in transfer check")
    stats={}
    for sample,rows in df.groupby("sample"):
        complete=rows.target_colour_complete & rows.alt_se.notna() & rows.alt_sn.notna()
        stats[sample]=dict(rows=len(rows),supported=int(rows.supported.sum()),
                           complete_error=int(complete.sum()))
    save_json(stage/"public/v26_paired_draw_numerics_summary.json",dict(
        sample=stats,eligible_spectral=spectral_parent,pilot_solution=inputs[0]["solution"],
        scope="First eligible registered origin in the 240-origin numerical pilot. Statistical model selection uses the independent wide experiment."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID") or len(sys.argv)!=2:
        raise SystemExit("Supply the SDSS archive inside Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",Path(sys.argv[1]))
