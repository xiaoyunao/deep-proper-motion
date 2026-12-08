"""Count both catalogues on the same measured reference/time geometry."""
import argparse
from collections import Counter
import json
import os
from pathlib import Path

from astropy.io import fits
import duckdb
import numpy as np
import pandas as pd

from .io import digest, save_json
from .paper_readout_v25 import BASELINE, CLOSURE

BINS=40


def support_mask(root):
    f=root/"native-area/private_supported_points_40.parquet"
    points=pd.read_parquet(f,columns=["pid","ok"])
    result=np.zeros((180*BINS,360*BINS),bool)
    supported=points.loc[points.ok,"pid"].to_numpy()
    tile,cell=np.divmod(supported,BINS**2)
    y,x=np.divmod(tile,360)
    b,a=np.divmod(cell,BINS)
    result[y*BINS+b,x*BINS+a]=True
    return result,f


def inside(mask,ra,dec):
    ra=np.asarray(ra,dtype=float);dec=np.asarray(dec,dtype=float)
    ok=np.isfinite(ra)&np.isfinite(dec)&(abs(dec)<=90.)
    taken=np.flatnonzero(ok)
    a=np.floor((ra[ok]%360.)*BINS).astype(int)
    b=np.clip(np.floor((dec[ok]+90)*BINS).astype(int),0,180*BINS-1)
    keep=np.zeros(len(ra),bool)
    keep[taken]=mask[b,a]
    return keep


def magnitude(r):
    return np.where(np.isfinite(r)&(r>0)&(r<40),np.digitize(r,[20,21,22,23])+1,0)


def record(counts,colour,mag):
    arrays=pd.DataFrame({**colour,"r_index":magnitude(mag)})
    for key,n in arrays.value_counts(dropna=False).items():
        counts["|".join(map(str,key))]+=int(n)


def run(base, xiao, output):
    root=base/"joint"
    closing=root/"catalogue/v22_catalogue_ownership_summary.json"
    if digest(closing)!=CLOSURE:raise ValueError("Wrong frozen catalogue")
    mask,points=support_mask(root)
    digest_before=digest(points)
    counts=Counter();ground=Counter();xiao_total=0;fitted=0
    stat=[xiao.stat().st_size,xiao.stat().st_mtime_ns]
    with fits.open(xiao,memmap=True,character_as_bytes=True) as f:
        table=f[1].data
        for start in range(0,len(table),500000):
            v=table[start:start+500000]
            keep=inside(mask,v["RA"],v["DEC"])
            if keep.any():
                v=v[keep]
                record(counts,dict(pm_source=np.char.strip(v["PM_SOURCE"].astype("U12")),
                                   desi_shape=np.char.strip(v["TYPE_DESI"].astype("U12"))),v["MAG_R"].astype(float))
                xiao_total+=len(v)
    with duckdb.connect(str(root/"catalogue/catalogue.duckdb"),read_only=True) as db:
        db.execute("set threads=6")
        query=db.execute("SELECT ra_deg,dec_deg,kind,magnitude FROM accepted")
        while True:
            v=query.fetch_df_chunk(vectors_per_chunk=144)
            if v.empty:break
            fitted+=len(v)
            v=v.loc[inside(mask,v.ra_deg,v.dec_deg)]
            record(ground,dict(kind=v.kind.to_numpy()),v.magnitude.to_numpy())
    if fitted!=json.loads(closing.read_text())["retained_common_epoch_solutions"]:
        raise ValueError("Frozen accepted source count changed")
    if sum(counts.values())!=xiao_total or stat!=[xiao.stat().st_size,xiao.stat().st_mtime_ns] or digest(points)!=digest_before:
        raise ValueError("Changed area or Xiao input")
    save_json(output,dict(baseline=BASELINE,closure_sha256=CLOSURE,geometry_points_sha256=digest_before,
        area_resolution_deg=1/BINS,xiao_fits_stat=stat,xiao_footprint_rows=xiao_total,ground_footprint_sources=sum(ground.values()),
        xiao_columns=["pm_source","desi_shape","r_index"],ground_columns=["kind","r_index"],
        r_groups=["missing_or_invalid","<20","20-21","21-22","22-23",">=23"],
        xiao_counts=dict(counts),ground_counts=dict(ground),slurm_job=os.environ["SLURM_JOB_ID"],
        scope="Same native reference/time sampled footprint, evaluated at each catalogue position. Xiao MAG_R is DESI r; v2.4 adopted r uses NSC then SDSS. These are marginal counts with separate photometric definitions and do not substitute for the per-object identity and common-r ledger."))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for x in ("base","xiao","output"):p.add_argument(x,type=Path)
    a=p.parse_args()
    if not os.getenv("SLURM_JOB_ID"):p.error("Use a CPU allocation")
    run(a.base,a.xiao,a.output)
