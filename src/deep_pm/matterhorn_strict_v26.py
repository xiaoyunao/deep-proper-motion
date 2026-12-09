"""Triangulate newly identified DESI quasars against the frozen external catalogues."""
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path
import json
import os

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.spatial import cKDTree

from . import footprint_qso_v24 as pair
from .exposure_catalogues import coordinates
from .io import digest, save_json
from .paper_readout_v25 import verified
from .spectroscopic_update_v26 import stats


def nsc(task):
    base,entry,signature=task
    name=entry["core"]
    old=base/"v2.5/aliases"/name
    source=old/"private_nsc_aliases.parquet"
    proof=json.loads((old/"receipt.json").read_text())
    if proof["binding"]["registration"]!=entry["source_receipt_sha256"]:
        raise ValueError("NSC archive registration changed")
    tab=base/"v2.6/private_spectra/nsc"/(name+".parquet")
    marker=tab.with_suffix(".json")
    ticket=[signature,proof["sha256"],digest(Path(__file__))]
    if marker.exists():
        m=json.loads(marker.read_text())
        if m["ticket"]!=ticket or digest(tab)!=m["sha256"]:
            raise ValueError("Changed NSC spectral candidate")
        return
    if digest(source)!=ticket[1]:
        raise ValueError("Changed archived NSC positions")
    data=pd.read_parquet(source).rename(columns=dict(zip(
        ["id","pmra","pmdec","pmraerr","pmdecerr","official_has_finite_pm"],["external",*pair.PM,"valid"])))
    partial=pair.candidates(data,1.,True)
    partial[["q","external","ra","dec",*pair.PM,"valid","separation"]].to_parquet(tab,index=False)
    save_json(marker,dict(ticket=ticket,sha256=digest(tab)))


def run(base,xiao):
    root=base/"v2.4/joint"
    work=base/"v2.6"
    spectra=work/"private_spectra"
    parent=root/"assessment/qso/private_final_spectral_pairing.parquet"
    verified(parent,parent.with_name("v24_spectral_pairing_summary.json"),"private_pair_sha256")
    signature=digest(spectra/"matterhorn_nominal.parquet")
    old=pd.read_parquet(parent,columns=["ra","dec"])
    new=pd.read_parquet(spectra/"matterhorn_nominal.parquet",columns=["ra","dec","prior_nominal_neighbor"])
    sky=pd.concat([old,new.loc[~new.prior_nominal_neighbor,["ra","dec"]]],ignore_index=True)
    pair._TREE=cKDTree(coordinates(sky.ra,sky.dec))
    candidates=pd.read_parquet(spectra/"incremental_matched.parquet")
    np.testing.assert_allclose(sky.loc[candidates.q,["ra","dec"]],candidates[["ra","dec"]],atol=0,rtol=0)
    entries=json.loads((root/"registration/private_full_coordinate_plan.json").read_text())["cores"]
    (spectra/"nsc").mkdir(exist_ok=True)
    workers=int(os.environ["SLURM_CPUS_PER_TASK"])
    with ProcessPoolExecutor(max_workers=workers,mp_context=get_context("fork")) as pool:
        for _ in pool.map(nsc,[(base,e,signature) for e in entries],chunksize=4):
            pass
    nsc_candidates=pd.concat((pd.read_parquet(spectra/"nsc"/(e["core"]+".parquet")) for e in entries),ignore_index=True)
    accept_n=pair.unique(nsc_candidates,True)
    del nsc_candidates
    original=json.loads((parent.parent/"private_input_binding.json").read_text())["xiao_stat"]
    if [xiao.stat().st_size,xiao.stat().st_mtime_ns]!=original:
        raise ValueError("Xiao baseline differs")
    parts=[]
    with fits.open(xiao,memmap=True) as hdus:
        data=hdus[1].data
        for i in range(0,len(data),300000):
            v=data[i:i+300000]
            keep=np.char.strip(v["PM_SOURCE"].astype("U8"))=="DESI"
            if keep.any():
                frame=pd.DataFrame(dict(external=i+np.flatnonzero(keep),ra=v["RA"][keep].astype(float),
                    dec=v["DEC"][keep].astype(float),**{k:v[c][keep].astype(float)
                    for k,c in zip(pair.PM,["PMRA","PMDEC","PMRA_ERR","PMDEC_ERR"])}))
                frame["valid"]=pair.valid(frame)
                near=pair.candidates(frame,1.,True,workers)
                if len(near):
                    parts.append(near)
    accept_x=pair.unique(pd.concat(parts,ignore_index=True),True)
    for tag,other in [("nsc",accept_n),("xiao",accept_x)]:
        cols=["external",*pair.PM]
        candidates=candidates.merge(other[["q",*cols]].rename(columns={c:tag+"_"+c for c in cols}),
                                    how="left",on="q",validate="one_to_one")
    candidates.to_parquet(spectra/"incremental_three.parquet",index=False)
    strict=candidates.dropna(subset=["ours_pm_e","nsc_pm_e","xiao_pm_e"])
    records={}
    for lo,hi in [(21,22),(22,23)]:
        s=strict.loc[strict.reference_r.between(lo,hi,inclusive="left")]
        records[str(lo)]={m:stats(s.assign(ours_pm_e=s[m+"_pm_e"],ours_pm_n=s[m+"_pm_n"])) for m in ["ours","xiao","nsc"]}
    save_json(work/"public/v26_matterhorn_strict_summary.json",dict(
        eligible_new=len(candidates),all_strict_new=len(strict),magnitude=records,
        parent=digest(spectra/"incremental_matched.parquet"),sha256=digest(spectra/"incremental_three.parquet"),
        scope="Net-new isolated official Matterhorn QSO inside frozen nominal footprint. Same-source comparison uses original position-based external gates and margins; runs after blind source freeze."))


if __name__=="__main__":
    import sys
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Run in Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",Path(sys.argv[1]))
