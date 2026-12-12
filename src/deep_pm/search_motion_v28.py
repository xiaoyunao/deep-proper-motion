"""Search real, buffered acquisition blocks for visits supporting frozen motion proposals."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from io import BufferedReader
import os
from pathlib import Path
from time import monotonic

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.spatial import cKDTree

from .astrometry import project, unproject, years
from .coordinate_metric import forward_jacobian
from .exposure_catalogues import coordinates
from .io import digest, read_summary, save_json
from .motion_corridor_v28 import candidates, MAS
from .production_targets_v27 import context, physical_groups
from .unified_trial_v27 import CheckedInput


FIELDS=["detection_id","survey","instrument","exposure_id","detector_id","observation_time","time_scale",
        "ra_deg","dec_deg","sigma_east_mas","sigma_north_mas","band","magnitude","magnitude_error","quality_flags"]
SEEDS=["origin","physical_id","ra_deg","dec_deg","reference_epoch","pm_e","pm_n","mode","cov4"]
SHARED=None


def gaia_seeds(source,outputs):
    path=source/"validation/gaia.csv"
    signature=outputs.get("validation/gaia.csv")
    if not signature or not path.is_file():
        return None
    if digest(path)!=signature:
        raise ValueError("Changed Gaia opportunity input")
    g=pd.read_csv(path,dtype={"source_id":str},low_memory=False)
    fields=["source_id","ra","dec","ref_epoch","pmra","pmdec","pmra_error","pmdec_error","ruwe","phot_g_mean_mag"]
    if not set(fields)<=set(g):
        return None
    g=g.dropna(subset=fields)
    speed=np.hypot(g.pmra,g.pmdec)
    g=g.loc[speed.between(50,2000)&g.ruwe.lt(1.4)&g.phot_g_mean_mag.lt(20)&
            g.pmra_error.between(.000001,2)&g.pmdec_error.between(.000001,2)].copy()
    # Fixed physical-ID parity separates proposals from held opportunities.
    held=g.source_id.map(lambda x:int(x)%7<3)
    g["mode"]=np.where(held,"gaia_holdout","gaia_seed")
    g["physical_id"]="DR3:"+g.source_id
    # These archives lack Gaia's full epoch covariance. Use a conservative
    # proposal covariance, and fit accepted states only to ground positions.
    g["cov4"]=[np.diag([50.**2,max(2.,2*x)**2,50.**2,max(2.,2*y)**2]).ravel()
               for x,y in zip(g.pmra_error,g.pmdec_error)]
    return g.rename(columns=dict(ra="ra_deg",dec="dec_deg",ref_epoch="reference_epoch",pmra="pm_e",pmdec="pm_n"))


def initialize(base):
    global SHARED
    w=base/"v2.8"
    path=w/"ground-seeds/summary.json"
    seal=read_summary(path)
    files=[]
    for part in seal["partitions"]:
        p=path.parent/("%02d.parquet"%part["bucket"])
        if digest(p)!=part["sha"]:
            raise ValueError("Changed registered ground proposals")
        files.append(str(p))
    data=pq.read_table(files,columns=SEEDS,use_threads=False)
    if len(data)!=seal["ground_tracks"]:
        raise ValueError("Ground seed denominator changed")
    tree=cKDTree(coordinates(data["ra_deg"].to_numpy(),data["dec_deg"].to_numpy()))
    groups,models,ref,_=context(base)
    SHARED=(data,tree,groups,models,dict(seeds=digest(path),reference=ref,code=digest(Path(__file__)),
                 geometry=digest(Path(__file__).with_name("motion_corridor_v28.py"))))


def search(entry):
    base=Path(os.environ["PSCRATCH"])/"deep-proper-motion"
    folder=Path(entry.get("_output_dir",base/"v2.8/search"))
    folder.mkdir(parents=True,exist_ok=True)
    data,tree,groups,models,signature=SHARED
    name=entry["core"]
    src=Path(entry["source"])
    binding=dict(signature,acquisition=entry["source_receipt_sha256"])
    extra=entry.get("_extra_controls",False)
    if extra:
        if "_output_dir" not in entry or folder==base/"v2.8/search":
            raise ValueError("Use an independent control directory")
        binding.update(control_extension="frozen-v29",plan=entry["_control_plan"])
    filename=entry.get("_fragment_index",name)
    if "_fragment" in entry:
        binding.update(fragment=entry["_fragment_sha"],index=filename)
    receipt=folder/(filename+".json")
    output=folder/(filename+".parquet")
    if receipt.exists():
        rec=read_summary(receipt)
        expected=dict(binding)
        if rec["binding"].get("code") in ("78dc34eafd4372948ed630e83c525f75e9191eb3f1f2672a41e4422081e4b975","c37360651e2c6cf91c0e9e89dc2bb96406b321cf9d0b58ae9c689c287ac396d3"):
            # The only earlier science-path difference is handling an empty CSV.
            # Every successfully written shard retains its original producer.
            expected["code"]=rec["binding"]["code"]
        if rec["binding"]!=expected or digest(output)!=rec["sha"]:
            raise ValueError("Changed HPM evidence")
        return rec["rows"]
    start=monotonic()
    manifest=src/"run_manifest.json"
    if digest(manifest)!=binding["acquisition"]:
        raise ValueError("Different acquisition receipt")
    outputs={k:v for history in read_summary(manifest)["stages"].values() if history[-1]["state"]=="completed"
             for k,v in history[-1]["outputs"].items()}
    lo,hi=entry["spec"]["ra"]
    south,north=entry["spec"]["dec"]
    center=coordinates([(lo+hi)/2],[(south+north)/2])[0]
    radius=(hi-lo+north-south)/2+.20
    local=tree.query_ball_point(center,2*np.sin(np.deg2rad(radius)/2))
    seeds=data.take(pa.array(local,type=pa.int64())).to_pandas()
    gaia=gaia_seeds(src,outputs)
    if gaia is not None and len(gaia):
        gaia["origin"]=name
        seeds=pd.concat([seeds,gaia[SEEDS]],ignore_index=True)
    if extra:
        from .chromatic_motion_v29 import extra_mask
        seeds=seeds.loc[extra_mask(seeds.physical_id,seeds["mode"])].reset_index(drop=True)
    counts=Counter()
    counts.update({"ground_in_corridor_box":len(local),"gaia_catalog_available":int(gaia is not None)})
    pieces=[]
    catalog=Path(entry.get("_fragment",src/"detections.csv"))
    if len(seeds):
        vec=coordinates(seeds.ra_deg,seeds.dec_deg)
        local_tree=cKDTree(vec)
        cov=np.stack(seeds.cov4.to_numpy()).reshape(-1,4,4)
        # Each retained early/late measurement is tested at its own TT time.
        # This is an upper bound for the prefilter, including measured offsets.
        maxzero=2*max(np.linalg.norm(m[2],axis=1).max() for m in models)
        checked=CheckedInput(catalog)
        with BufferedReader(checked,buffer_size=1024**2) as handle:
            for f in pd.read_csv(handle,usecols=FIELDS,chunksize=120000,low_memory=False,
                                 dtype={"exposure_id":str,"detector_id":str}):
                counts["detections"]+=len(f)
                if f.empty:
                    continue
                f=f.loc[f.time_scale.eq("TT")&np.isfinite(f.ra_deg+f.dec_deg+f.observation_time)&
                        f.dec_deg.between(-90,90)].copy()
                if not len(f):
                    continue
                t=years(f.observation_time)
                if np.any((t<1900)|(t>2100)):
                    raise ValueError("Epoch beyond registered sky indexing domain")
                err=f[["sigma_east_mas","sigma_north_mas"]].to_numpy(float)
                usable=np.isfinite(err).all(1)&(err>0).all(1)&(err.max(1)<=1500)
                counts["uninformative_native_error"]+=int((~usable).sum())
                dt=max(abs(t-2015.5).max(),abs(t-2016.).max())+1
                reach=(dt*2000+12000+maxzero+30000)/MAS
                near=local_tree.query(coordinates(f.ra_deg,f.dec_deg),distance_upper_bound=reach)[0]
                f=f.loc[usable & np.isfinite(near)].reset_index(drop=True)
                if not len(f):
                    continue
                _,_,component,gid=physical_groups(f,groups)
                for k,m in enumerate(models):
                    j=np.flatnonzero(component==k)
                    if not len(j):
                        continue
                    obs=f.iloc[j].reset_index(drop=True)
                    xy=project(obs.ra_deg,obs.dec_deg,m[0])-m[2][gid[j]]
                    sky=unproject(xy,m[0])
                    inv=np.linalg.inv(forward_jacobian(obs.ra_deg,obs.dec_deg,m[0]))
                    rc=inv@m[4][gid[j]]@inv.transpose(0,2,1)
                    use=np.linalg.eigvalsh(rc)[:,-1]<=500**2
                    counts["large_reference_error"]+=int((~use).sum())
                    obs=obs.loc[use].reset_index(drop=True)
                    uv=np.column_stack((sky[use],years(obs.observation_time),obs.sigma_east_mas,obs.sigma_north_mas))
                    if not len(obs):
                        continue
                    for yr,ix in obs.groupby(np.floor(uv[:,2])).indices.items():
                        # The incoherent control changes direction with epoch.
                        for label,off in [("actual",(0,0)),("shifted",(12000,0)),
                                          ("incoherent",(12000*(-1)**int(yr),12000*(-1)**(int(yr)//2)))]:
                            if extra and label=="actual":
                                continue
                            sm=np.arange(len(seeds)) if extra or label=="actual" else np.flatnonzero(
                                pd.util.hash_pandas_object(seeds.physical_id,index=False).to_numpy()%16==0)
                            if not len(sm):
                                continue
                            s=seeds.iloc[sm]
                            hits=candidates(s.ra_deg.to_numpy(),s.dec_deg.to_numpy(),s.reference_epoch.to_numpy(),
                                s.pm_e.to_numpy(),s.pm_n.to_numpy(),cov[sm],uv[ix],off,rc[use][ix])
                            if not len(hits):
                                continue
                            si=sm[hits[:,0].astype(int)]
                            rows=obs.iloc[ix[hits[:,1].astype(int)]].copy()
                            rows["seed"]=seeds.physical_id.to_numpy()[si]
                            rows["route"]=seeds["mode"].to_numpy()[si]
                            rows["trial"]=label
                            rows["chi2_pred"]=hits[:,2]
                            pieces.append(rows)
        if checked.hash.hexdigest()!=entry.get("_fragment_sha",outputs["detections.csv"]):
            raise ValueError("Normalized acquisition SHA changed")
    frame=(pd.concat(pieces,ignore_index=True) if pieces else pd.DataFrame(columns=FIELDS+["seed","route","trial","chi2_pred"]))
    part=output.with_suffix(".part")
    frame.to_parquet(part,index=False,compression="zstd")
    part.replace(output)
    save_json(receipt,dict(binding=binding,sha=digest(output),rows=len(frame),counts=dict(counts),
              input_bytes=catalog.stat().st_size,elapsed=monotonic()-start))
    return len(frame)


if __name__=="__main__":
    if not os.environ.get("SLURM_JOB_ID"):
        raise SystemExit("Use NERSC Slurm")
    p=argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=12)
    p.add_argument("--part",type=int,default=0)
    p.add_argument("--parts",type=int,default=1)
    p.add_argument("--pilot",action="store_true")
    p.add_argument("--empty-core",action="append",default=[])
    args=p.parse_args()
    b=Path(os.environ["PSCRATCH"])/"deep-proper-motion"
    entries=read_summary(b/"v2.4/joint/registration/private_full_coordinate_plan.json")["cores"]
    if args.empty_core:
        wanted=set(args.empty_core)
        entries=[e for e in entries if e["core"] in wanted]
        if len(entries)!=len(wanted):
            raise ValueError("Unknown empty-origin registration")
        for e in entries:
            with (Path(e["source"])/"detections.csv").open("rb") as handle:
                header=handle.readline()
                if not header or handle.read(1):
                    raise ValueError("Empty-origin repair requires an actual header-only input")
    elif args.pilot:
        entries=[entries[i] for i in np.linspace(0,len(entries)-1,12,dtype=int)]
    else:
        entries=entries[args.part::args.parts]
    initialize(b)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i,n in enumerate(pool.map(search,entries,chunksize=1)):
            if i<12 or i%100==0:
                print("Origin",i+1,"of",len(entries),n,flush=True)
