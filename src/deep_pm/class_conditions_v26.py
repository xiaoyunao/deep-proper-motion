"""Transfer the galaxy zero point on common instrument, seeing and neighbour support."""
import os
from pathlib import Path

import duckdb
import healpy as hp
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from .exposure_catalogues import coordinates
from .held_sky_v26 import calibration
from .io import digest, save_json
from .reference_visits_v26 import read
from .variance_footprint_v26 import weighted
from .coordinate_metric import forward_jacobian


def resolved_neighbour(target, field):
    """At least one other frozen M0 position between 0.7 and 5 arcsec."""
    if not len(field):
        return np.zeros(len(target), dtype=bool)
    tree = cKDTree(coordinates(field.ra, field.dec))
    q = coordinates(target.ra, target.dec)
    radii = 2 * np.sin(np.deg2rad(np.array([.7, 5.]) / 3600) / 2)
    inner, outer = [tree.query_ball_point(q, r, return_length=True) for r in radii]
    return outer > inner


def galaxy_visits(db, work, root, cores):
    db.execute("""CREATE TEMP TABLE visits(ref VARCHAR, component INT, id VARCHAR,
               early BOOLEAN, instrument VARCHAR, band VARCHAR, seeing DOUBLE)""")
    for core in cores:
        path = work/"visits"/(core+".parquet")
        receipt = read(path.with_suffix(".json"))
        if not receipt["rows"]:
            continue
        if digest(path) != receipt["sha256"]:
            raise ValueError("Changed visit partition")
        frame = pd.read_parquet(path, columns=["reference","component","detection_id","is_holdout",
            "group","ra_deg","dec_deg","survey","instrument","band","fwhm"])
        for comp, g in frame.loc[frame.is_holdout & frame.component.ge(0)].groupby("component"):
            graph = root/"reference"/f"component-{comp:04d}"/"private_c0_unfiltered.npz"
            center, names, _, _, gcov, _ = calibration(graph)
            index = names.get_indexer(g["group"])
            if (index < 0).any():
                raise ValueError("Missing C0 group")
            inverse = np.linalg.inv(forward_jacobian(g.ra_deg.to_numpy(),g.dec_deg.to_numpy(),center))
            local = inverse @ gcov[index] @ inverse.transpose(0,2,1)
            use = np.diagonal(local,axis1=1,axis2=2).max(axis=1) <= 12.**2
            part = g.loc[use,["reference","component","detection_id","survey","instrument","band","fwhm"]].copy()
            part["survey"] = part.survey.eq("SDSS")
            db.register("part",part)
            db.execute("INSERT INTO visits SELECT * FROM part")
            db.unregister("part")
    db.execute("""CREATE TEMP TABLE conditions AS SELECT ref,component,count(*) AS visits,
          string_agg(DISTINCT instrument,';' ORDER BY instrument) FILTER (WHERE NOT early) AS instruments,
          string_agg(DISTINCT band,';' ORDER BY band) FILTER (WHERE NOT early) AS bands,
          median(seeing) FILTER (WHERE NOT early AND seeing BETWEEN 0.1 AND 15) AS seeing
          FROM visits GROUP BY ref,component""")
    if db.sql("SELECT count(*)-count(DISTINCT id) FROM visits").fetchone()[0]:
        raise ValueError("Repeated visit in common support")
    db.execute("DROP TABLE visits")
    glob = str(work/"galaxy-map-inputs/*.parquet")
    return db.execute("""SELECT g.ra,g.dec,g.e,g.n,g.dominant_run AS run,g.runs,g.years AS span,
             g.r AS r_sdss,g.gi,c.seeing,c.instruments,c.bands,'galaxy' AS sample
             FROM read_parquet(?) g JOIN conditions c
             ON g.reference=c.ref AND g.component=c.component AND g.visits=c.visits""",[glob]).fetchdf()


def summarize(frame, keys):
    finite = frame.dropna(subset=keys)
    groups = finite.groupby(["sample","mag",*keys], observed=True,sort=False)
    cells = groups.agg(size=("e","size"),east=("e","median"),north=("n","median")).reset_index()
    galaxy = cells.loc[cells["sample"].eq("galaxy")].drop(columns="sample")
    rows=[]
    for (sample,mag), target in cells.loc[cells["sample"].ne("galaxy")].groupby(["sample","mag"],observed=True):
        merged = target.merge(galaxy, on=["mag",*keys],suffixes=("_target","_galaxy"),validate="one_to_one")
        good = merged.loc[merged.size_target.ge(3) & merged.size_galaxy.ge(15)]
        row=dict(sample=sample,magnitude=str(mag),eligible=int(target["size"].sum()),targets=int(good.size_target.sum()),
                 galaxies=int(good.size_galaxy.sum()),cells=len(good),runs=int(good.run.nunique()))
        if len(good):
            row["difference_p16_p50_p84"]=[weighted(good[a+"_target"]-good[a+"_galaxy"],good.size_target)
                                           for a in ("east","north")]
        rows.append(row)
    return rows


def run(base):
    work=base/"v2.6"
    root=base/"v2.4/joint"
    folder=work/"private_colour"
    sel=read(folder/"selection.json")
    qproof=work/"public/v26_color_pm_summary.json"
    gproof=work/"public/v26_held_galaxies_summary.json"
    cores=sel["cores"]
    if len(cores)!=read(qproof)["cores"] or sel["registry_sha256"]!=digest(root/"registration/private_full_coordinate_plan.json"):
        raise ValueError("Changed colour-trial footprint")
    with duckdb.connect() as db:
        db.execute("SET threads=6")
        db.execute("SET memory_limit='12GB'")
        db.execute("SET temp_directory=?", [os.environ["TMPDIR"]])
        db.execute(f"ATTACH '{root}/catalogue/catalogue.duckdb' AS m0 (READ_ONLY)")
        galaxies=galaxy_visits(db,work,root,cores)
        pieces=[]
        for core in cores:
            p=folder/"pm"/(core+".parquet")
            if digest(p)!=read(p.with_suffix(".json"))["sha"]:
                raise ValueError("Changed target partition")
            pieces.append(pd.read_parquet(p,columns=["sample","run","runs","ra","dec","span","r_sdss","gi","seeing","e0","n0"]).assign(core=core))
        target=pd.concat(pieces,ignore_index=True)
        db.register("targets",target)
        targets=db.sql("""SELECT t.* EXCLUDE (core,e0,n0),e0 AS e,n0 AS n,m.bands,m.instruments FROM targets t
                   JOIN m0.accepted m ON m.core=t.core AND m.ra_deg=t.ra AND m.dec_deg=t.dec""").fetchdf()
        if targets.duplicated(["sample","ra","dec"]).any() or len(targets)>len(target):
            raise ValueError("Nonunique frozen target state")
        parent=len(target)
        del target,pieces
        frame=pd.concat([targets,galaxies],ignore_index=True).dropna(subset=["r_sdss","gi","span","run","bands","instruments"])
        frame=frame.loc[frame.r_sdss.between(15,23,inclusive="left")].copy().reset_index(drop=True)
        frame["sky"]=hp.ang2pix(8,frame.ra,frame.dec,lonlat=True)
        frame["run"]=frame.run.astype(str)
        frame["single"]=frame.runs.eq(1)
        frame["mag"]=pd.cut(frame.r_sdss,[15,20,21,22,23],right=False,labels=["15-20","20-21","21-22","22-23"])
        frame["rbin"]=np.floor(frame.r_sdss*2)
        frame["colorbin"]=np.floor(frame.gi*2)
        frame["spanbin"]=np.floor(frame.span/5)
        frame["seeingbin"]=np.floor(frame.seeing*2)
        centers=frame.sky.unique()
        neighbours={int(c):[int(c),*[int(p) for p in hp.get_all_neighbours(8,c) if p>=0]] for c in centers}
        pixels=np.arange(hp.nside2npix(128))
        ra,dec=hp.pix2ang(128,pixels,lonlat=True)
        mapping=pd.DataFrame(dict(pixel128=pixels,sky=hp.ang2pix(8,ra,dec,lonlat=True)))
        db.register("mapping",mapping.loc[mapping.sky.isin({p for v in neighbours.values() for p in v})])
        db.execute("""CREATE TEMP TABLE positions AS SELECT sky,ra_deg AS ra,dec_deg AS dec
                   FROM m0.accepted JOIN mapping USING(pixel128) ORDER BY sky""")
        frame["close"]=False
        for c,idx in frame.groupby("sky",sort=False).groups.items():
            field=db.execute("SELECT ra,dec FROM positions WHERE sky IN (SELECT unnest(?))",[neighbours[c]]).fetchdf()
            frame.loc[idx,"close"]=resolved_neighbour(frame.loc[idx],field)
    keys=["sky","run","single","rbin","colorbin","spanbin"]
    stats={}
    for name,extra in [("same_footprint",[]),("instrument_and_bands",["instruments","bands"]),
                       ("instrument_bands_seeing_neighbour",["instruments","bands","seeingbin","close"])]:
        stats[name]=summarize(frame,keys+extra)
    save_json(work/"public/v26_class_conditions_summary.json",dict(
        origins=len(cores),source_target_rows=parent,owned_target_rows=len(targets),
        held_with_all_fit_visits=len(galaxies),conditions=stats,
        target_receipt=digest(qproof),galaxy_receipt=digest(gproof),
        scope="Identical frozen colour-trial footprint. Only galaxies whose full fitted visit count is recovered in their chosen component. Exact NSC instrument set and filter set, median NSC FWHM in 0.5 arcsec bins, other frozen M0 position at 0.7 to 5 arcsec at J2015.5. At least 3 targets and 15 galaxies per cell; weighted medians of conditional class differences. Catalogue neighbours do not identify unresolved blends."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
