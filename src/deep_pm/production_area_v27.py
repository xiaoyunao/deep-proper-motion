"""Integrate native polygons and real distinct visits under the adopted group policy."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path
from time import monotonic

from astropy.io import fits
import duckdb
from numba import types
from numba.typed import Dict
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from .alias_closure_v25 import literal
from .astrometry import basis
from .exposure_catalogues import inside
from .footprint_raster_v24 import chip_geometry, sdss_geometry, sdss_window_mask
from .footprint_supported_area_v24 import mark
from .io import digest,save_json
from .production_closure_v27 import scope_dir
from .production_targets_v27 import context
from .reference_visits_v26 import read


def geometry(base, name, index, section, bins, mask, output,detached=False):
    groups,models,sha,_=context(base,detached)
    receipt=Path(section)/"receipt.json"
    ticket=dict(source=digest(receipt),reference=sha,bins=bins,
                scope=digest(output/"mask.json"),kernel=digest(Path(mark.py_func.__code__.co_filename)))
    signature=output/f"{name}-{index:03d}.json"
    target=signature.with_suffix(".parquet")
    if signature.is_file():
        r=read(signature)
        if r["ticket"]!=ticket or r["sha"]!=digest(target):
            raise ValueError("Changed native area shard")
        return target
    valid=pd.Index(list(groups))
    comps=np.array([groups[s][0] for s in valid])
    # The new primary geometry requires a finite adopted group. The
    # historical 12 mas application cut belongs to the old quality mask.
    frames=np.asarray([basis(*m[0]) for m in models])
    cov=np.zeros((len(valid),2,2))
    tiles=Dict.empty(key_type=types.int64,value_type=types.float64[:,:,::1])
    def add(labels, g, identity):
        mark(tiles,bins,comps,frames,cov,valid.get_indexer(labels),*g,None,mask,np.asarray(identity),False)
    for file in read(receipt)["ticket"]["files"]:
        if name=="late":
            f=pd.read_parquet(file)
            labels="NSC:"+f.exposure.astype(str)
            # Across shards, min/max needs an identical numeric physical
            # exposure token. The adopted group index supplies that token.
            add(labels,chip_geometry(f),valid.get_indexer(labels))
        else:
            with fits.open(file,memmap=True) as h:
                data=h[1].data
                for start in range(0,len(data),20000):
                    f=data[start:start+20000]
                    f=f[sdss_window_mask(f,301)]
                    runs=f["RUN"].astype(np.int64)
                    labels=np.char.add(np.char.add(np.char.add("SDSS:",runs.astype(str)),":"),f["CAMCOL"].astype(str))
                    add(labels,sdss_geometry(f),runs)
    schema=pa.schema([("id",pa.int64()),("lo",pa.float64()),("hi",pa.float64()),
                      ("first_group",pa.int32()),("last_group",pa.int32())])
    tmp=target.with_suffix(".part")
    with pq.ParquetWriter(tmp,schema,compression="zstd") as writer:
        for k in sorted(tiles):
            minutes=tiles[k].reshape(4,-1)
            usable=np.flatnonzero(np.isfinite(minutes[0]))
            writer.write_table(pa.Table.from_arrays([usable+np.int64(k)*bins**2,*minutes[:2,usable],
                              *minutes[2:,usable].astype(np.int32)],schema=schema))
    tmp.replace(target)
    save_json(signature,dict(ticket=ticket,sha=digest(target),tiles=len(tiles)))
    return target


def integrate(files, output, entries, bins):
    stride=bins**2
    period=64800*stride
    dirs={}
    for e in entries:
        w,east,s,n=map(float,[*e["spec"]["ra"],*e["spec"]["dec"]])
        for a in range(int(np.floor(w)),int(np.ceil(east))):
            for d in range(int(np.floor(s)),int(np.ceil(n))):
                dirs.setdefault((d+90)*360+a%360,[]).append(e["spec"])
    totals=np.zeros(6)
    by_tile=[]
    with duckdb.connect() as db:
        db.execute("SET threads=12")
        db.execute("SET memory_limit='36GB'")
        db.execute("SET temp_directory=?",[os.environ["TMPDIR"]])
        for survey,paths in files.items():
            db.execute(f"""CREATE TEMP TABLE {survey} AS SELECT id,min(lo) AS lo,max(hi) AS hi,
                min(first_group)<>max(last_group) AS independent FROM read_parquet(?) GROUP BY 1""",
                [[str(p) for p in paths]])
        stream=db.execute(f"""SELECT id%{period} AS pixel,bool_or(e.id IS NOT NULL) AS sdss_covered,
                    bool_or(l.id IS NOT NULL) AS nsc_covered,
                    bool_or(coalesce(e.independent,false) AND e.hi>e.lo) AS sdss_time,
                    bool_or(coalesce(l.independent,false) AND l.hi>l.lo) AS nsc_time,
                    bool_or(e.id IS NOT NULL AND l.id IS NOT NULL AND greatest(e.hi,l.hi)>least(e.lo,l.lo)) AS joint,
                    bool_or(e.id IS NOT NULL AND l.id IS NOT NULL AND
                            (e.independent OR l.independent) AND greatest(e.hi,l.hi)>least(e.lo,l.lo)) AS joint_multi
                FROM early e FULL OUTER JOIN late l USING(id) GROUP BY 1 ORDER BY 1""").fetch_record_batch(200000)
        for b in stream:
            f=b.to_pandas()
            p=f.pixel.to_numpy()
            tile=p//stride
            a=tile%360+(p%bins+.5)/bins
            d=tile//360-90+((p%stride)//bins+.5)/bins
            lat=np.deg2rad(d-.5/bins)
            cell=np.rad2deg(np.sin(lat+np.deg2rad(1/bins))-np.sin(lat))/bins
            z=f.drop(columns=["pixel"]).to_numpy()
            for t in np.unique(tile):
                ix=np.flatnonzero(tile==t)
                keep=np.zeros(len(ix),bool)
                for spec in dirs.get(int(t),[]):
                    keep|=inside(a[ix],d[ix],spec)
                values=np.sum(z[ix[keep]]*cell[ix[keep],None],axis=0)
                if np.any(values):
                    by_tile.append([int(t%360),int(t//360)-90,*values.tolist()])
                    totals+=values
    return totals,by_tile


def call(task):
    return geometry(*task)


def run(base,scope,bins,workers):
    start=monotonic()
    work=base/"v2.7/main-production"
    detached=scope=="detached"
    closure=scope_dir(work,scope)
    ticket=read(closure/"receipt.json")
    plan=read(base/"v2.4/joint/registration/private_full_coordinate_plan.json")["cores"]
    entries=[e for e in plan if e["core"] in ticket["binding"]["inputs"]]
    out=work/f"native-area-{scope}-{bins}"
    out.mkdir(exist_ok=True)
    mask=np.zeros(64800,bool)
    for item in entries:
        w,e=item["spec"]["ra"]
        s,n=item["spec"]["dec"]
        for x in range(int(np.floor(w)),int(np.ceil(e))):
            for y in range(int(np.floor(s)),int(np.ceil(n))):
                mask[(y+90)*360+x%360]=True
    save_json(out/"mask.json",dict(closure=digest(closure/"receipt.json"),tiles=np.flatnonzero(mask)))
    context(base,detached)
    tasks=[]
    for name in ("early","late"):
        root=base/"v2.4/geometry"/f"private_{name}_{bins}.json"
        for i,section in enumerate(read(root)["directories"]):
            tasks.append((base,name,i,section,bins,mask,out,detached))
    with ProcessPoolExecutor(max_workers=workers) as p:
        result=list(p.map(call,tasks,chunksize=1))
    files={s:[p for p in result if p.name.startswith(s+"-")] for s in ("early","late")}
    values,geom=integrate(files,out,entries,bins)
    keys=["sdss_covered","nsc_covered","sdss_motion","nsc_motion","joint_motion","joint_multi_epoch"]
    save_json(base/"v2.7/public"/f"v27_production_area_{scope}_summary.json",dict(
        areas_sqdeg=dict(zip(keys,values)),cells=geom,columns=["ra_bin","dec_bin",*keys],
        registered_origins=len(entries),cell_deg=1/bins,seconds=monotonic()-start,
        closure=digest(closure/"receipt.json"),
        binding=digest(out/"mask.json"),scope="Native CCD and scan polygons, adopted finite reference groups, "
              "same-component joint observations, actual distinct physical runs/exposures. Position opportunity uses "
              "the same resolved cells. Reference precision flags and per-source magnitude limits are not an area cut."))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("scope",choices=["complete","ready","detached"])
    p.add_argument("--bins",choices=[20,40],type=int,default=20)
    p.add_argument("--workers",type=int,default=8)
    a=p.parse_args()
    if not os.getenv("SLURM_JOB_ID"):
        p.error("Use NERSC Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",a.scope,a.bins,a.workers)
