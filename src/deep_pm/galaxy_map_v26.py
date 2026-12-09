"""Map independent M0 galaxy motions, their sampling support and common uncertainty."""
from pathlib import Path
import os

import duckdb
import healpy as hp
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from .io import digest, save_json
from .reference_visits_v26 import read

NSIDE=16


def area(root):
    path=root/"native-area/private_supported_points_40.parquet"
    proof=read(path.with_name("v24_native_reference_area_40_summary.json"))
    if digest(path)!=proof["private_points_sha256"]:
        raise ValueError("Changed footprint integration")
    out=np.zeros(hp.nside2npix(NSIDE))
    for part in pq.ParquetFile(path).iter_batches(batch_size=250000):
        pid=part.column(0).to_numpy()[part.column(1).to_numpy(zero_copy_only=False)]
        tile,sub=np.divmod(pid,1600)
        y=tile//360*40+sub//40
        dec=y/40-90
        ra=(tile%360*40+sub%40+.5)/40
        pix=hp.ang2pix(NSIDE,ra,dec+.5/40,lonlat=True)
        weight=np.rad2deg(np.sin(np.deg2rad(dec+1/40))-np.sin(np.deg2rad(dec)))/40
        out+=np.bincount(pix,weights=weight,minlength=len(out))
    np.testing.assert_allclose(out.sum(),proof["reference_and_time_sqdeg"],rtol=2e-9)
    return out


def statistics(part,pixel):
    pm=part[["e","n"]].to_numpy()
    zero=np.median(pm,axis=0)
    run,labels=pd.factorize(part.dominant_run,sort=True)
    record=dict(n=len(pm),runs=len(labels),median=zero.tolist(),
                nmad=(1.4826*np.median(abs(pm-zero),axis=0)).tolist())
    if len(pm)<30:
        return record
    common=np.stack(part.common_draw).reshape(len(pm),-1,2).astype(float)
    common-=common.mean(axis=1,keepdims=True)
    # Draw numbers have meaning within a component. Scramble them independently
    # between disconnected components, preserving within-component correlations.
    rng=np.random.default_rng(261209+int(pixel))
    for component in part.component.unique():
        ix=np.flatnonzero(part.component.to_numpy()==component)
        common[ix]=common[ix][:,rng.permutation(common.shape[1]),:]
    shifted=np.median(pm[:,None,:]+common,axis=0)-zero
    record["reference_delta_p16_p84"]=np.quantile(shifted,[.16,.84],axis=0).tolist()
    if len(labels)>1:
        order=np.argsort(pm,axis=0)
        repeat=[]
        for _ in range(128):
            multiplicity=np.bincount(rng.integers(len(labels),size=len(labels)),minlength=len(labels))[run]
            ranked=multiplicity[order].cumsum(axis=0)
            idx=np.argmax(ranked>=(multiplicity.sum()+1)//2,axis=0)
            repeat.append(pm[order[idx,np.arange(2)],np.arange(2)])
        record["dominant_run_p025_p975"]=np.quantile(repeat,[.025,.975],axis=0).tolist()
    return record


def run(base):
    work=base/"v2.6"
    pm=work/"private_galaxy_pm"
    native=area(base/"v2.4/joint")
    inputs={}
    cells=[]
    with duckdb.connect() as db:
        db.execute("SET memory_limit='6GB'")
        db.execute("SET threads="+os.environ["SLURM_CPUS_PER_TASK"])
        db.execute(f"SET temp_directory='{os.environ['TMPDIR']}'")
        # A physical galaxy is in one hash bucket even when fitted in two
        # disconnected frames. Prefer the best supported fit deterministically.
        for bucket in range(512):
            path=pm/f"{bucket}.parquet"
            marker=read(path.with_suffix(".json"))
            if digest(path)!=marker["sha256"]:
                raise ValueError("Changed held galaxy fit")
            inputs[bucket]=marker["sha256"]
            if not marker["count"]:
                continue
            data=pd.read_parquet(path)
            if len(data)!=marker["count"]:
                raise ValueError("Incomplete source partition")
            keep=data[data.held].sort_values(["visits","component"],ascending=[False,True]).drop_duplicates("reference")
            if not len(keep):
                continue
            keep=keep.copy()
            keep["cell"]=hp.ang2pix(NSIDE,keep.ra.to_numpy()%360,keep.dec.to_numpy(),lonlat=True)
            dest=work/"galaxy-map-inputs"
            dest.mkdir(exist_ok=True)
            keep.to_parquet(dest/f"{bucket}.parquet",index=False,compression="zstd")
        files=sorted((work/"galaxy-map-inputs").glob("*.parquet"))
        if not files:
            raise ValueError("No independent galaxies")
        frame=db.read_parquet([str(p) for p in files])
        frame.create_view("held")
        # Sort once; adjacent arrow batches may split a HEALPix cell.
        stream=db.execute("select cell,e,n,dominant_run,component,common_draw from held order by cell").fetch_record_batch(64000)
        carry=pd.DataFrame()
        for block in stream:
            batch=pd.concat([carry,block.to_pandas()],ignore_index=True)
            last=batch.cell.iloc[-1]
            for pix,p in batch[batch.cell!=last].groupby("cell",sort=False):
                cells.append(dict(pixel=int(pix),area_deg2=float(native[pix]),**statistics(p,pix)))
            carry=batch[batch.cell==last]
        if len(carry):
            pix=int(carry.cell.iloc[0])
            cells.append(dict(pixel=pix,area_deg2=float(native[pix]),**statistics(carry,pix)))
    accepted=[c for c in cells if c["n"]>=30]
    save_json(work/"public/v26_held_galaxies_summary.json",dict(nside=NSIDE,min_n=30,
        count=sum(c["n"] for c in cells),pixels_ge30=len(accepted),
        footprint_in_displayed_pixels_deg2=sum(c["area_deg2"] for c in accepted),
        supported_grid_deg2=float(native.sum()),cells=cells,inputs=inputs,
        frame="M0, J2015.5 ICRS. Held identities only. Uncertainties distinguish early run reweighting and synchronous reference draws."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Run on a compute allocation")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
