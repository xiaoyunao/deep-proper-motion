"""Paired physical-night DCR and reference-purity trial on signed visit shards."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from .astrometry import years
from .color_trial_v26 import core_model, registration
from .continuous_reference import verify_directory
from .exposure_catalogues import coordinates
from .io import digest, save_json
from .reference_visits_v26 import optional_input, read
from .unified_selection_v27 import locus, sdss_rows


def hashed(value):
    return int.from_bytes(sha256(("v27-holdout:"+str(value)).encode()).digest(),"big")


def test_fold(value):
    return hashed(value)%5 if pd.notna(value) else -1


def gaia_matches(source, frame):
    """Unique epoch-propagated DR3 counterpart with significantly nonzero motion."""
    columns=["ra","dec","ref_epoch","pmra","pmdec","pmra_error","pmdec_error","ruwe"]
    path=source/"validation/gaia.csv"
    if not len(frame) or not optional_input(source,"validation/gaia.csv"):
        return set(),False
    g=pd.read_csv(path,usecols=lambda c:c in columns)
    if not set(columns)<=set(g):
        return set(),False
    g=g.dropna().query("ruwe < 1.4 and pmra_error > 0 and pmdec_error > 0")
    if g.empty:
        return set(),True
    u=coordinates(g.ra,g.dec)
    a=np.deg2rad(g.ra)
    east=np.column_stack((-np.sin(a),np.cos(a),np.zeros(len(g))))
    v=(east*g.pmra.to_numpy()[:,None]+np.cross(u,east)*g.pmdec.to_numpy()[:,None])*np.deg2rad(1/3600000)
    sig=(abs(g.pmra/g.pmra_error)>5)|(abs(g.pmdec/g.pmdec_error)>5)
    matches=set()
    for _,obs in frame.groupby("exposure_id"):
        t=years(obs.observation_time)
        xyz=u+(np.median(t)-g.ref_epoch.to_numpy())[:,None]*v
        xyz/=np.linalg.norm(xyz,axis=1)[:,None]
        sky=coordinates(obs.ra_deg,obs.dec_deg)
        dist,idx=cKDTree(xyz).query(sky,k=2)
        back=cKDTree(sky).query(xyz,k=1)[1]
        found=(dist[:,0]<np.deg2rad(.4/3600))&(dist[:,1]>np.deg2rad(.8/3600))
        found &= back[idx[:,0]]==np.arange(len(obs))
        found &= sig.to_numpy()[idx[:,0]]
        matches.update(obs.reference[found])
    return matches,True


def prepare(task):
    base,entry,external,archive=task
    core=entry["core"]
    source=Path(entry["source"])
    visit=base/"v2.6/visits"/(core+".parquet")
    ticket=read(visit.with_suffix(".json"))
    if not ticket["rows"]:
        return pd.DataFrame()
    if digest(visit)!=ticket["sha256"] or entry["source_receipt_sha256"]!=ticket["ticket"]["source"]:
        raise ValueError("Visit receipt mismatch")
    f=pd.read_parquet(visit)
    key=pd.util.hash_pandas_object(f.reference,index=False).to_numpy()
    f=f.loc[(~f.is_holdout if not external else False) | (f.is_holdout & (key%64==0))].copy()
    if f.empty:
        return f
    early=f.survey.eq("SDSS")
    f["external_origin"]=external
    f["moving_dr3"]=False
    f["gaia_available"]=False
    f["star_locus"]=False
    f["locus_domain"]=False
    f["native_good"]=False
    if early.any():
        rows=f.loc[early]
        photo=sdss_rows(rows.detection_id,archive)
        loc=locus(photo).reindex(rows.detection_id)
        for col,field in [("star_locus","locus_compatible"),("locus_domain","locus_domain")]:
            f.loc[early,col]=loc[field].to_numpy()
        flags=photo.loc[rows.detection_id,"flags"].to_numpy(np.uint32)
        flags2=photo.loc[rows.detection_id,"flags2"].to_numpy(np.uint32)
        f.loc[early,"native_good"]=((flags & 0x40004)==0)&~(((flags & 0x1000)!=0)&((flags2 & 0x1000)!=0))
        moving,available=gaia_matches(source,rows)
        f["moving_dr3"]=f.reference.isin(moving)
        f["gaia_available"]=available
    if (~early).any():
        if digest(verify_directory(source,("detections.csv",)))!=entry["source_receipt_sha256"]:
            raise ValueError("Source data receipt mismatch")
        wanted=set(f.loc[~early,"detection_id"])
        values=[]
        for chunk in pd.read_csv(source/"detections.csv",usecols=["detection_id","quality_flags"],chunksize=150000):
            values.append(chunk.loc[chunk.detection_id.isin(wanted)])
        flag=pd.concat(values).set_index("detection_id",verify_integrity=True).quality_flags.reindex(f.loc[~early,"detection_id"])
        valid=flag.notna()&flag.between(0,255)&flag.eq(np.floor(flag))
        f.loc[~early,"native_good"]=valid.to_numpy()&((flag.fillna(0).to_numpy(int)&252)==0)
    return f


def checkpoint(task):
    base,entry,external,archive=task
    directory=base/"v2.7/paired/shards"
    path=directory/(entry["core"]+".parquet")
    marker=path.with_suffix(".json")
    ticket=[digest(Path(__file__)),digest(Path(__file__).with_name("unified_selection_v27.py")),
            entry["source_receipt_sha256"],digest(base/"v2.6/visits"/(entry["core"]+".json")),external]
    if marker.exists():
        rec=read(marker)
        if rec["ticket"]!=ticket or (rec["rows"] and digest(path)!=rec["output"]):
            raise ValueError("Changed signed reference preparation")
    else:
        f=prepare(task)
        if len(f):
            tmp=path.with_suffix(".part")
            f.to_parquet(tmp,index=False,compression="zstd")
            tmp.replace(path)
        rec=dict(rows=len(f),output=digest(path) if len(f) else None,ticket=ticket)
        save_json(marker,rec)
    return path if rec["rows"] else None


def run(base,archive,workers,mode):
    w=base/"v2.7"
    registry=base/"v2.4/joint/registration/private_full_coordinate_plan.json"
    entries=read(registry)["cores"]
    old=registration(entries)
    prior={e["core"] for e in old}
    extra=sorted((e for e in entries if e["core"] not in prior and test_fold(e["core"])==0),
                 key=lambda e:hashed(e["core"]))[:128]
    combined=[(base,e,False,archive) for e in old]+[(base,e,True,archive) for e in extra]
    path=w/"paired/visits.parquet"
    if mode=="prepare":
        path.parent.mkdir(exist_ok=True)
        (path.parent/"shards").mkdir(exist_ok=True)
        with ProcessPoolExecutor(max_workers=workers) as pool:
            parts=list(pool.map(checkpoint,combined,chunksize=1))
        frames=[pd.read_parquet(p) for p in parts if p is not None]
        f=pd.concat(frames,ignore_index=True)
        if f.detection_id.duplicated().any():
            raise ValueError("Physical exposure identity duplicated")
        identity=f.groupby("reference").agg(locus=("star_locus","max"),domain=("locus_domain","max"),
            moving=("moving_dr3","max"),dr3=("gaia_available","max"),held=("is_holdout","first"))
        f["reference_eligible"]=f.native_good & ~f.reference.map(identity.locus)
        tmp=path.with_suffix(".part")
        f.to_parquet(tmp,index=False,compression="zstd")
        tmp.replace(path)
        counts={k:int(v) for k,v in identity.sum().items()}
        counts.update(moving_locus=int((identity.moving & identity.locus).sum()),moving_domain=int((identity.moving & identity.domain).sum()))
        save_json(w/"public/v27_reference_trial_intake_summary.json",dict(registry=digest(registry),visit_sha=digest(path),
            original_origins=len(old),external_origins=len(extra),rows=len(f),references=len(identity),
            counts=counts,bad_native_by_survey=f.loc[~f.native_good].groupby("survey").size().to_dict(),
            scope="Thinned physical reference identities; colour compatibility measured in SDSS model grz. DR3 moving matches are lower limits."))
        return
    if digest(path)!=read(w/"public/v27_reference_trial_intake_summary.json")["visit_sha"]:
        raise ValueError("Changed trial input")
    f=pd.read_parquet(path)
    folder=w/"paired"/mode
    folder.mkdir(exist_ok=True)
    results=[]
    mechanism=[]
    full_folder=folder/"all_band_diagnostic"
    full_folder.mkdir(exist_ok=True)
    quality = "native" if mode=="quality" else mode=="strict"
    for comp,part in f.loc[f.component.ge(0)].groupby("component"):
        part=part.reset_index(drop=True)
        if mode!="quality":
            mechanism.append(core_model(base,int(comp),part,output=full_folder,strict=quality))
        results.append(core_model(base,int(comp),part,archive,output=folder,strict=quality,
                                  eligible_kinds={"DECam/g","DECam/r","DECam/VR"}))
    save_json(w/f"public/v27_{mode}_allband_mechanism_summary.json",dict(groups=mechanism))
    save_json(w/f"public/v27_{mode}_geometry_summary.json",dict(groups=results))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use NERSC Slurm")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("mode",choices=["prepare","original","quality","strict"])
    p.add_argument("--workers",type=int,default=12)
    a=p.parse_args()
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",a.archive,a.workers,a.mode)
