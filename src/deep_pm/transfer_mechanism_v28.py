"""Compare held QSO and galaxy centroids under the same observed conditions."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from io import BufferedReader
from pathlib import Path
import os

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from .astrometry import project
from .color_design_v26 import observing_geometry
from .coordinate_metric import forward_jacobian
from .exposure_catalogues import coordinates
from .io import digest,read_summary,save_json
from .paired_reference_v27 import test_fold
from .production_targets_v27 import context,physical_groups
from .sdss_colour_cov_v26 import measured_colours
from .unified_selection_v27 import observing_night
from .unified_trial_v27 import CheckedInput


SHARED=None


def one(e):
    b,archive,labels,groups,models=SHARED
    src=Path(e["source"])
    name=e["core"]
    par=b/"v2.7/main-production/origins"/(name+".parquet")
    # Read one fixed origin once. Spectral labels contain no measured ground PM.
    a=pd.read_parquet(par,columns=["physical_id","fit_ids"])
    a=a.merge(labels,left_on="physical_id",right_on="external",validate="one_to_one")
    if a.empty: return pd.DataFrame()
    keys=a[["physical_id","fit_ids","Z"]].explode("fit_ids").dropna(subset=["fit_ids"]).rename(columns={"fit_ids":"detection_id"})
    ticket=src/"run_manifest.json"
    if digest(ticket)!=e["source_receipt_sha256"]: raise ValueError("Changed spectral visit acquisition")
    hashes={k:v for hist in read_summary(ticket)["stages"].values() if hist[-1]["state"]=="completed"
            for k,v in hist[-1]["outputs"].items()}
    columns=["detection_id","ra_deg","dec_deg","observation_time","time_scale","survey","exposure_id",
             "detector_id","instrument","band","magnitude","fwhm","morphology"]
    data=CheckedInput(src/"detections.csv")
    with BufferedReader(data,buffer_size=1024**2) as stream:
        selected=[block.loc[block.detection_id.isin(keys.detection_id)] for block in pd.read_csv(stream,usecols=columns,
                  chunksize=120000,dtype={"exposure_id":str,"detector_id":str},low_memory=False)]
    if data.hash.hexdigest()!=hashes["detections.csv"]: raise ValueError("Changed native epochs")
    f=pd.concat(selected,ignore_index=True).merge(keys,on="detection_id",validate="one_to_one")
    if not len(f): return f
    early=f.survey.eq("SDSS")
    colours=measured_colours(f.loc[early,"detection_id"],archive)
    cs=f.loc[early,["detection_id","physical_id"]].merge(colours,on="detection_id").groupby("physical_id")[["ri","gi"]].median()
    f["colour"]=np.where(early,f.physical_id.map(cs.ri),f.physical_id.map(cs.gi))
    f["night"]=observing_night(f)
    f["group"],_,f["component"],f["index"]=physical_groups(f,groups)
    f=f.loc[f.night.notna()&f.time_scale.eq("TT")&f.component.ge(0)].copy()
    f["fold"]=f.night.map(test_fold)
    parts=[]
    for k,chunk in f.groupby("component"):
        m=models[k]
        chunk=chunk.reset_index(drop=True)
        xy=project(chunk.ra_deg,chunk.dec_deg,m[0])-m[2][chunk["index"].to_numpy()]
        train=chunk.fold.ne(0).to_numpy()
        stationary=pd.DataFrame(xy[train]).groupby(chunk.physical_id.to_numpy()[train]).median()
        ok=(~train)&chunk.physical_id.isin(stationary.index).to_numpy()
        if not ok.any(): continue
        held=chunk.loc[ok].reset_index(drop=True)
        jac=forward_jacobian(held.ra_deg,held.dec_deg,m[0])
        diff=np.linalg.solve(jac,(xy[ok]-stationary.loc[held.physical_id].to_numpy())[:,:,None])[:,:,0]
        kinds,zenith,_,_=observing_geometry(held,m[0])
        skyz=np.linalg.solve(jac,zenith[:,:,None])[:,:,0]
        tan=np.linalg.norm(skyz,axis=1)
        unit=np.divide(skyz,tan[:,None],out=np.full_like(skyz,np.nan),where=(tan>1.e-6)[:,None])
        held["kind"]=kinds
        held["par"]=np.sum(diff*unit,axis=1)
        held["perp"]=diff[:,1]*unit[:,0]-diff[:,0]*unit[:,1]
        parts.append(held)
    return pd.concat(parts,ignore_index=True) if parts else pd.DataFrame()


def run(b,archive):
    global SHARED
    w=b/"v2.8/residuals"
    old=b/"v2.7/main-production/closure/private_spectra.parquet"
    qs=pd.read_parquet(old,columns=["q","external"])
    zpath=b/"v2.6/private_spectra/incremental_matched.parquet"
    z=pd.read_parquet(zpath,columns=["q","Z"]).drop_duplicates("q")
    qs=qs.merge(z,on="q",how="left",validate="one_to_one")
    parent=read_summary(b/"v2.4/joint/registration/private_full_coordinate_plan.json")["cores"]
    marks=b/"v2.7/paired/shards"
    eligible=[e for e in parent if (marks/(e["core"]+".parquet")).is_file()]
    fixed=sorted(eligible,key=lambda e:sha256(("transfer-20261212:"+e["core"]).encode()).digest())[:64]
    groups,models,version,_=context(b)
    SHARED=b,archive,qs,groups,models
    with ProcessPoolExecutor(max_workers=12) as pool:
        allrows=pd.concat(pool.map(one,fixed),ignore_index=True)
    results=[]
    joined=[]
    galpath=w/"private_matched_conditions.parquet"
    gal=pd.read_parquet(galpath,columns=["reference","is_holdout","group","kind","ra_deg","dec_deg","colour","mag","seeing",
                                         "parallel_mas","perpendicular_mas"])
    gal=gal.loc[gal.is_holdout].dropna().copy()
    by=gal.groupby(["kind","group"]).indices
    if len(allrows):
        allrows=allrows.drop_duplicates(["physical_id","detection_id"])
        for (kind,group),q in allrows.groupby(["kind","group"]):
            if (kind,group) not in by: continue
            g=gal.iloc[by[kind,group]]
            tree=cKDTree(coordinates(g.ra_deg,g.dec_deg))
            near=tree.query_ball_point(coordinates(q.ra_deg,q.dec_deg),2*np.sin(np.deg2rad(.2)/2))
            for r,idx in zip(q.itertuples(),near):
                if not idx or not np.isfinite(r.colour+r.fwhm+r.magnitude+r.par+r.perp): continue
                x=g.iloc[idx]
                x=x.loc[(x.colour-r.colour).abs().le(.5)&(x.mag-r.magnitude).abs().le(.5)&(x.seeing-r.fwhm).abs().le(.5)]
                if x.reference.nunique()<3: continue
                joined.append(dict(kind=kind,group=group,night=r.night,source=r.physical_id,redshift=r.Z,
                    delta_parallel=r.par-x.parallel_mas.median(),delta_perpendicular=r.perp-x.perpendicular_mas.median()))
    frame=pd.DataFrame(joined,columns=["kind","group","night","source","redshift","delta_parallel","delta_perpendicular"])
    frame.to_parquet(w/"private_qso_galaxy_transfer.parquet",index=False)
    for kind,g in frame.groupby("kind"):
        for label,h in [("all",g),("z<1",g.loc[g.redshift.lt(1)]),("1<=z<2",g.loc[g.redshift.ge(1)&g.redshift.lt(2)]),("z>=2",g.loc[g.redshift.ge(2)])]:
            y=h.groupby("source")[["delta_parallel","delta_perpendicular"]].median()
            n=h.groupby("night")[["delta_parallel","delta_perpendicular"]].median()
            results.append(dict(kind=kind,z=label,visits=len(h),qsos=len(y),nights=len(n),groups=h.group.nunique(),
                    median_mas=y.median().tolist() if len(y) else None,
                    across_night_p16_p84=n.quantile([.16,.84]).to_numpy().tolist() if len(n)>=5 else None))
    save_json(w/"qso_galaxy_transfer.json",dict(frame=version,selected_origins=len(fixed),
        registered_origins=len(eligible),held_visits=len(allrows),matched_visits=len(frame),rows=results,
        support=dict(radius_deg=.2,observed_colour_mag=.5,band_mag=.5,seeing_arcsec=.5,min_distinct_galaxies=3),
        scope="Diagnostic with no fit or model choice. Independent QSO centroids are relative to the source median on other physical nights; galaxy comparators have the same survey/filter and physical group. Redshift available only on securely keyed incremental spectra. Across-night range describes variation, not uncertainty in the mean."))


if __name__=="__main__":
    if not os.environ.get("SLURM_JOB_ID"): raise SystemExit("Use NERSC Slurm")
    p=ArgumentParser()
    p.add_argument("archive",type=Path)
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",p.parse_args().archive)
