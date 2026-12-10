"""Measure stellar-locus selection on actual held-out DESI spectroscopic classes."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import os
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.spatial import cKDTree
from .exposure_catalogues import coordinates
from .io import save_json,digest
from .reference_visits_v26 import read
from .unified_selection_v27 import sdss_rows,locus,physical_row


def colours(task):
    ids, archive = task
    return locus(sdss_rows(ids, archive))


def run(base,catalogue,archive,workers=1):
    w=base/"v2.7"
    path=w/"paired/visits.parquet"
    if digest(path)!=read(w/"public/v27_reference_trial_intake_summary.json")["visit_sha"]:
        raise ValueError("Changed trial reference identities")
    f=pd.read_parquet(path,columns=["reference","detection_id","survey","ra_deg","dec_deg","moving_dr3","is_holdout","star_locus","locus_domain"])
    early=f[f.survey.eq("SDSS")].copy()
    ids = early.detection_id.drop_duplicates().tolist()
    batches = [[] for _ in range(workers)]
    for name in ids:
        run, camcol, field, _ = physical_row(name)
        batches[(run * 61 + camcol * 11 + field) % workers].append(name)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        p = pd.concat(pool.map(colours, [(b,archive) for b in batches if b])).reindex(early.detection_id)
    print("READ_SDSS_PHOTOMETRY",len(ids),flush=True)
    early["gr"]=p.gr0.to_numpy()
    early["gz"]=p.gz0.to_numpy()
    early["sigma"]=p.locus_se.to_numpy()
    selected=early.groupby("reference").agg(gr=("gr","median"),gz=("gz","median"),sigma=("sigma","median"),
        compatible=("star_locus","max"),domain=("locus_domain","max"),moving=("moving_dr3","max"),held=("is_holdout","first"))
    # Use a measured NSC direction near the spectroscopic epoch, not the
    # older SDSS median longitude at the 0/360 seam.
    parent=f.loc[f.survey.eq("NSC")].drop_duplicates("reference").set_index("reference")
    selected=selected.join(parent[["ra_deg","dec_deg"]],how="inner")
    sky=coordinates(selected.ra_deg,selected.dec_deg)
    tree=cKDTree(sky)
    nearby=[]
    with fits.open(catalogue,memmap=True,character_as_bytes=True,lazy_load_hdus=True) as h:
        data = h[1].data
        required = ["TARGET_RA","TARGET_DEC","TARGETID","ZCAT_PRIMARY","ZWARN","SPECTYPE","DELTACHI2"]
        names = set(data.names)
        if not set(required)<=names:
            raise ValueError("Missing official classification columns")
        has_fibre = "COADD_FIBERSTATUS" in names
        print("START_DESI_SCAN",len(data),flush=True)
        # Use native FITS column views in ascending contiguous row blocks.
        # Avoid astropy's lazy logical decoder re-slicing the parent FITS table.
        data = np.asarray(data)
        for start in range(0,len(data),250000):
            c = data[start:start+250000]
            flag = c["ZCAT_PRIMARY"]
            if flag.dtype.kind == "b":
                primary = flag
            else:
                primary = flag == (b"T" if flag.dtype.kind == "S" else ord("T"))
            good = primary & (c["ZWARN"]==0) & (c["DELTACHI2"]>=25)
            if has_fibre:
                good &= c["COADD_FIBERSTATUS"]==0
            ix=np.flatnonzero(good & np.isfinite(c["TARGET_RA"]+c["TARGET_DEC"]))
            pos=coordinates(c["TARGET_RA"][ix],c["TARGET_DEC"][ix])
            dist,idx=tree.query(pos,k=2,workers=workers,distance_upper_bound=np.deg2rad(1.2/3600))
            take=np.isfinite(dist[:,0])
            if take.any():
                ci=ix[take]
                nearby.append(pd.DataFrame(dict(id=c["TARGETID"][ci].astype(np.int64),ra=c["TARGET_RA"][ci].astype(float),dec=c["TARGET_DEC"][ci].astype(float),
                    cls=np.char.strip(c["SPECTYPE"][ci].astype(str)),j=idx[take,0],d=dist[take,0],d2=dist[take,1])))
            if start % 2000000 == 0:
                print("DESI_SCAN",start,flush=True)
    print("FINISH_DESI_SCAN",flush=True)
    if not nearby:
        raise ValueError("No spectral opportunity in trial")
    matches=pd.concat(nearby,ignore_index=True)
    if matches.id.duplicated().any():
        raise ValueError("Multiple primary classifications of a targeting identity")
    stree=cKDTree(coordinates(matches.ra,matches.dec))
    dback,rev=stree.query(sky,k=2)
    scale=180*3600/np.pi
    j=matches.j.to_numpy()
    matched=(rev[j,0]==np.arange(len(matches))) & (matches.d*scale<.5) & ((matches.d2-matches.d)*scale>.3)&((dback[j,1]-dback[j,0])*scale>.3)
    m=matches.loc[matched].reset_index(drop=True)
    selected["spec"]="unclassified"
    selected.loc[selected.index[m.j],"spec"]=m.cls.to_numpy()
    xe=np.linspace(-.5,2.1,66)
    ye=np.linspace(-.6,3.5,83)
    density={}
    table=[]
    for (held,cls),g in selected.groupby(["held","spec"]):
        field=g[g.domain]
        h,_,_=np.histogram2d(field.gr,field.gz,bins=[xe,ye])
        density[str(held)+"/"+cls]=h.astype(int).tolist()
        table.append(dict(holdout=bool(held),spectral_class=cls,total=len(g),
            with_locus=len(field),compatible=int(field.compatible.sum()),moving=int(g.moving.sum()),
            moving_in_domain=int(field.moving.sum()),moving_excluded=int((field.moving&field.compatible).sum())))
    save_json(w/"public/v27_reference_spectral_classes_summary.json",dict(catalogue="DESI DR1 Iron v1 zall-pix",
        input_sha=digest(catalogue),selection="ZCAT_PRIMARY, ZWARN=0, DELTACHI2>=25, COADD_FIBERSTATUS=0 when available; reciprocal 0.5 arcsec, 0.3 arcsec margin",
        reference_count=len(selected),spectral_matches=int(matched.sum()),counts=table,x_edges=xe,y_edges=ye,
        density=density,scope="SDSS model grz (dereddened), trial references with NSC and SDSS. Static spectral identity coverage limits inference for moving stars."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    p=argparse.ArgumentParser()
    p.add_argument("catalogue",type=Path)
    p.add_argument("archive",type=Path)
    p.add_argument("--workers",type=int,default=1)
    a=p.parse_args()
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",a.catalogue,a.archive,a.workers)
