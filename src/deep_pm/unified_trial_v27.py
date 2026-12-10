"""A registered narrow-field trial of the broad target policy on actual detections."""
from collections import Counter
from hashlib import sha256
from io import BufferedReader, RawIOBase
from pathlib import Path
from time import monotonic, process_time
import argparse
import os

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from .astrometry import project,unproject,years
from .color_trial_v26 import registration
from .continuous_reference import verify_directory
from .coordinate_metric import projected_covariance,native_covariance,fit_vector_motion,reference_covariance,forward_jacobian
from .exposure_catalogues import coordinates,inside
from .full_coordinate_catalogue import member_key
from .full_coordinate_sources import component_map
from .held_sky_v26 import calibration
from .io import digest,save_json
from .nsc_measurement_identity import measurement_ids
from .policy_pilot_v27 import order
from .precision_v03 import calibration_groups
from .reference_visits_v26 import read
from .standard_motion import icrs_motion
from .unified_selection_v27 import sdss_rows,target_mask,observing_night


class CheckedInput(RawIOBase):
    def __init__(self, path):
        self.source=path.open("rb",buffering=0)
        self.hash=sha256()

    def readable(self):
        return True

    def readinto(self, buffer):
        count=self.source.readinto(buffer)
        self.hash.update(memoryview(buffer)[:count])
        return count

    def close(self):
        self.source.close()
        super().close()


def raw_errors(frame,source):
    missing=frame[["sigma_east_mas","sigma_north_mas"]].isna().any(axis=1)
    n=0
    for survey,file in [("NSC","nsc_object.csv"),("SDSS","sdss.csv")]:
        mask=missing & frame.survey.eq(survey)
        if not mask.any() or not (source/file).exists():
            continue
        receipt=read(verify_directory(source,()))
        expected={name:value for versions in receipt["stages"].values()
                  for stage in versions[-1:] if stage["state"]=="completed"
                  for name,value in stage["outputs"].items()}
        if file not in expected:
            raise ValueError(f"Unsigned published position-error input: {file}")
        columns=["exposure","ccdnum","measid","objid","raerr","decerr"]
        required=pd.Index(frame.detection_id[mask])
        serials=required.str.split(":",n=1).str[1].str.split("@",n=1).str[0]
        matches=np.full((len(required),2),np.nan)
        seen=np.zeros(len(required),bool)
        checked=CheckedInput(source/file)
        with BufferedReader(checked,buffer_size=1024**2) as input_file:
            for data in pd.read_csv(input_file,usecols=lambda c:c.lower() in columns,
                                    dtype={"objid":str,"OBJID":str},chunksize=200_000):
                data.columns=data.columns.str.lower()
                key="measid" if survey=="NSC" else "objid"
                data=data[data[key].astype(str).isin(serials)]
                names="NSC:"+measurement_ids(data).astype(str) if survey=="NSC" else "SDSS:"+data.objid.astype(str)
                slots=required.get_indexer(names)
                selected=slots>=0
                slots=slots[selected]
                if seen[slots].any() or len(np.unique(slots))!=len(slots):
                    raise ValueError("Repeated native position-error identity")
                matches[slots]=data.loc[selected,["raerr","decerr"]].to_numpy(float)
                seen[slots]=True
        if checked.hash.hexdigest()!=expected[file]:
            raise ValueError(f"Changed published position-error input: {file}")
        values=matches*1000
        # Exact published missing values must never create giant finite covariance.
        values[(values<=0)|~np.isfinite(values)|(values==999999000)]=np.nan
        cols=["sigma_east_mas","sigma_north_mas"]
        old=frame.loc[mask,cols].to_numpy().copy()
        updated=np.where(np.isnan(old),values,old)
        n+=int(np.isfinite(updated).all(1).sum())
        frame.loc[mask,cols]=updated
    return n


def one(base,entry,archive,whole=False):
    start=monotonic()
    cpu=process_time()
    source=Path(entry["source"])
    if digest(verify_directory(source,("detections.csv",)))!=entry["source_receipt_sha256"]:
        raise ValueError("Wrong native input")
    root=base/"v2.4/joint"
    spec=entry["spec"]
    ra=float(np.mean(np.unwrap(np.deg2rad(spec["ra"]))))*180/np.pi%360
    dec=float(np.mean(spec["dec"]))
    center=coordinates([ra],[dec])[0]
    radius=.065
    def inner(ra,dec,rad):
        if whole:
            return inside(np.asarray(ra),np.asarray(dec),spec,halo=.004 if rad>radius else 0)
        return coordinates(ra,dec)@center>=np.cos(np.deg2rad(rad))
    d=pd.concat([c[inner(c.ra_deg,c.dec_deg,radius+.004)] for c in pd.read_csv(source/"detections.csv",chunksize=200000,low_memory=False)],ignore_index=True)
    if not len(d):
        return dict(rows=0,seconds=monotonic()-start)
    restored=raw_errors(d,source)
    photo=sdss_rows(d.loc[d.survey.eq("SDSS"),"detection_id"],archive)
    allowed=target_mask(d,photo)
    d=d.loc[allowed].copy()
    if not len(d):
        return dict(rows=0,seconds=monotonic()-start)
    d["group"]=calibration_groups(d)
    mapping,_=component_map(str(root))
    d["component"]=d["group"].map(mapping)
    d["night"]=observing_night(d)
    d["photo"]=np.nan
    r=d.band.eq("r")&d.survey.eq("NSC")&d.magnitude_error.gt(0)&d.magnitude.between(-10,50)
    d.loc[r,"photo"]=d.loc[r,"magnitude"]
    if len(photo):
        valid=photo.er.gt(0)&photo.r.between(-10,50)
        early=d.survey.eq("SDSS")
        d.loc[early,"photo"]=d.loc[early,"detection_id"].map(photo.r[valid])
    ref_path=root/"input"/entry["core"]/"reference.parquet"
    refs=pd.read_parquet(ref_path,columns=["detection_id","is_holdout"]).set_index("detection_id").is_holdout
    d["training_candidate"]=d.detection_id.map(refs).eq(False)
    result=[]
    conflicts=Counter()
    for comp,f in d.dropna(subset=["component"]).groupby("component"):
        chart,names,b,draw,gcov,sha=calibration(root/f"reference/component-{int(comp):04d}/private_c0_unfiltered.npz")
        gid=names.get_indexer(f["group"])
        if (gid<0).any():
            raise ValueError("Inconsistent native group map")
        xy=project(f.ra_deg,f.dec_deg,chart)-b[gid]
        sky=unproject(xy,chart)
        unit=coordinates(sky[:,0],sky[:,1])
        tree=cKDTree(unit)
        time=years(f.observation_time)
        err=f[["sigma_east_mas","sigma_north_mas"]].to_numpy()
        cov=projected_covariance(f.ra_deg,f.dec_deg,chart,native_covariance(err,50.))
        obs=f.exposure_id.to_numpy()
        ids=f.detection_id.to_numpy()
        survey=f.survey.to_numpy()
        mag=f.photo.to_numpy()
        nights=f.night.to_numpy()
        used=np.zeros(len(f),bool)
        # Reproducible static discovery. An inflated error can indicate competition;
        # flag that opportunity without absorbing unrelated neighbours into a track.
        for seed in np.argsort(ids):
            if used[seed]:
                continue
            idx=np.asarray(tree.query_ball_point(unit[seed],2*np.sin(np.deg2rad(1/3600)/2)),int)
            free=idx[~used[idx]]
            ranked=free[np.lexsort((ids[free],np.linalg.norm(unit[free]-unit[seed],axis=1)))]
            _,first=np.unique(obs[ranked],return_index=True)
            ix=np.sort(ranked[first])
            used[ix]=True
            if not inner([sky[seed,0]],[sky[seed,1]],radius)[0]:
                continue
            independent_neighbor=len(idx)>len(ix)
            if independent_neighbor:
                # Distinct detections in >=2 shared exposures support a real close
                # neighbour. Ambiguous single-exposure alternatives stay in the ledger.
                others=np.setdiff1d(idx,ix)
                coincident=np.intersect1d(obs[ix],obs[others])
                if len(coincident)<2:
                    conflicts["unresolved_neighbour_tracks"]+=1
                    continue
            late=survey[ix]=="NSC"
            values=mag[ix][late & np.isfinite(mag[ix])]
            phot="NSC_DR2_MAG_AUTO"
            if not len(values):
                values=mag[ix][~late & np.isfinite(mag[ix])]
                phot="SDSS_DR17_modelMag" if len(values) else "unknown"
            m=float(np.median(values)) if len(values) else None
            if m is not None and m>=23.5:
                conflicts["known_fainter"]+=1
                continue
            state=None
            mode="one_time_position"
            if len(ix)>=2 and np.ptp(time[ix])>0:
                fit=fit_vector_motion(xy[ix],time[ix],cov[ix],2015.5)
                common,_=reference_covariance(fit.influence,draw[gid[ix]].transpose(1,0,2))
                state=icrs_motion(fit.coeff[0],fit.coeff[1],chart,fit.cov+common)
                mode=("nsc_only" if late.all() else "sdss_only" if not late.any() else "joint_two_epoch" if len(ix)==2 else "joint_multi_epoch")
                if not inner(*[[v] for v in state["position_deg"]],radius)[0]:
                    conflicts["reference_epoch_outside"]+=1
                    continue
            result.append(dict(member_sha=member_key(ids[ix]),ids=ids[ix].tolist(),graph=sha,select_mag=m,magnitude_source=phot,
                phot_n=len(values),mode=mode,n=len(ix),runs=len(set(obs[ix][~late])),local_nights=len(set(nights[ix][late])),
                span=float(np.ptp(time[ix])),crowded=independent_neighbor,reference_candidate=bool(f.training_candidate.iloc[ix].any()),
                legacy_error_limit_exceeded=bool((err[ix]>200).any()),shape=f.morphology.iloc[ix].tolist(),
                native_flags=f.quality_flags.iloc[ix].astype(str).tolist(),position=state["position_deg"] if state else sky[seed],
                pm=state["pm_icrs_masyr"] if state else None,cov4=np.asarray(state["covariance"]).ravel().tolist() if state else None))
    out=base/("v2.7/full_core_trial" if whole else "v2.7/target_trial")
    out.mkdir(exist_ok=True)
    path=out/(entry["core"]+".parquet")
    frame=pd.DataFrame(result)
    frame.to_parquet(path,index=False)
    return dict(input_bytes=(source/"detections.csv").stat().st_size,output_bytes=path.stat().st_size,rows=len(frame),finite=sum(r["pm"] is not None for r in result),counts=dict(Counter(r["mode"] for r in result)),
        unknown_mag=sum(r["select_mag"] is None for r in result),target_detections=len(d),unmapped_groups=int(d.component.isna().sum()),restored_errors=restored,
        conflicts=conflicts,output=digest(path),cpu_seconds=process_time()-cpu,seconds=monotonic()-start)


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    from concurrent.futures import ProcessPoolExecutor
    p=argparse.ArgumentParser()
    p.add_argument("archive",type=Path)
    p.add_argument("--cost",action="store_true")
    a=p.parse_args()
    base=Path(os.environ["PSCRATCH"])/"deep-proper-motion"
    e=sorted(registration(read(base/"v2.4/joint/registration/private_full_coordinate_plan.json")["cores"]),key=lambda e:order(e["core"]))[:16]
    if a.cost:
        e.sort(key=lambda entry:(Path(entry["source"])/"detections.csv").stat().st_size)
        e=[e[i] for i in [1,5,9,13]]
    with ProcessPoolExecutor(max_workers=8) as pool:
        result=list(pool.map(one,[base]*len(e),e,[a.archive]*len(e),[a.cost]*len(e)))
    save_json(base/("v2.7/public/v27_full_core_cost_summary.json" if a.cost else "v2.7/public/v27_unified_target_trial_summary.json"),dict(origins=len(e),whole_core=a.cost,registered_radius_deg=None if a.cost else .065,records=result,
        scope="Registered geometry, frozen C0, trial of target admission and conditional errors. Cross-core closure and training-source cross-covariance are pending."))
