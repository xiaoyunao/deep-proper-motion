"""Compare populations with shared sky, scan, colour, magnitude and time support."""
import os
from pathlib import Path

import duckdb
import healpy as hp
import numpy as np
import pandas as pd

from .io import digest, save_json
from .reference_visits_v26 import read
from .variance_footprint_v26 import weighted


def run(work):
    galaxy=work/"public/v26_held_galaxies_summary.json"
    target=work/"public/v26_color_pm_summary.json"
    gr=read(galaxy)
    tr=read(target)
    files=sorted((work/"private_colour/pm").glob("*.parquet"))
    files=[p for p in files if not p.name.endswith(".band.parquet")]
    if len(files)!=tr["cores"]:
        raise ValueError("Missing transfer origins")
    pieces=[]
    for f in files:
        if digest(f)!=read(f.with_suffix(".json"))["sha"]:
            raise ValueError("Unverified paired catalogue")
        pieces.append(pd.read_parquet(f,columns=["sample","run","runs","ra","dec","span","r_sdss","gi","seeing","shape","airmass","nchild","e0","n0","e1","n1"]))
    stars=pd.concat(pieces,ignore_index=True)
    keys=["sky","run","rbin","colorbin","spanbin","single"]
    stars=stars.dropna(subset=["r_sdss","gi","span","run"]).copy()
    stars["sky"]=hp.ang2pix(8,stars.ra,stars.dec,lonlat=True)
    stars["run"]=stars.run.astype(str)
    stars["rbin"]=np.floor(stars.r_sdss*2).astype(int)
    stars["colorbin"]=np.floor(stars.gi*2).astype(int)
    stars["spanbin"]=np.floor(stars.span/5).astype(int)
    stars["single"]=stars.runs.eq(1)
    wanted=stars[keys].drop_duplicates()
    with duckdb.connect() as db:
        db.execute("SET threads=4")
        db.execute("SET memory_limit='7GB'")
        db.register("wanted",wanted)
        # The galaxy map inputs already have the identical physical-source
        # preference for overlapping calibration components. RING resolution
        # must be converted via true coordinates, not integer pixel division.
        db.execute("create table reference_rows(sky int,run varchar,rbin int,colorbin int,spanbin int,single boolean,e double,n double)")
        for f in sorted((work/"galaxy-map-inputs").glob("*.parquet")):
            g=pd.read_parquet(f,columns=["ra","dec","dominant_run","r","gi","years","runs","e","n"]).dropna()
            if not len(g):
                continue
            grp=pd.DataFrame(dict(sky=hp.ang2pix(8,g.ra,g.dec,lonlat=True),run=g.dominant_run.astype(str),
                rbin=np.floor(g.r*2).astype(int),colorbin=np.floor(g.gi*2).astype(int),
                spanbin=np.floor(g.years/5).astype(int),single=g.runs.eq(1),e=g.e,n=g.n))
            db.register("part",grp)
            db.execute("insert into reference_rows select part.* from part semi join wanted using("+",".join(keys)+")")
            db.unregister("part")
        cols=",".join(keys)
        cells=db.sql("select "+cols+",count(*) galaxies,median(e) ge,median(n) gn from reference_rows group by "+cols).fetchdf()
    stats={}
    for group,targets in stars.groupby("sample"):
        for name,lower,upper in [("bright",15,20),("21-22",21,22),("22-23",22,23)]:
            selected=targets.loc[targets.r_sdss.between(lower,upper,inclusive="left")]
            if selected.empty: continue
            pairs=selected.merge(cells,on=keys,how="inner",validate="many_to_one")
            groups=pairs.groupby(keys).agg(n=("e0","size"),galaxies=("galaxies","first"),
                te=("e0","median"),tn=("n0","median"),ge=("ge","first"),gn=("gn","first")).reset_index()
            good=groups[(groups.n>=3)&(groups.galaxies>=15)]
            row=dict(eligible=len(selected),matched_sources=int(good.n.sum()),cells=len(good),
                     independent_runs=int(good.run.nunique()),matched_galaxies=int(good.galaxies.sum()))
            if len(good):
                row["target_minus_galaxy_median_p16_p50_p84"]=[
                    weighted(good[t]-good[g],good["n"]) for t,g in (("te","ge"),("tn","gn"))]
            stats[group+"/"+name]=row
    save_json(work/"public/v26_class_zero_summary.json",dict(samples=stats,
        galaxy_input=digest(galaxy),target_input=digest(target),held_total=gr["count"],
        definition="M0 per-cell median target minus galaxy PM residual, source-count weighted across common cells. Native observed SDSS r/g-i in 0.5 mag bins, same dominant early run, NSIDE8, one/multi SDSS run and 5 yr span bins. At least 3 targets and 15 galaxies per cell. Percentiles measure spatial/condition spread, not independent-source confidence intervals. Stellar external residuals also contain error in their reference PM."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion/v2.6")
