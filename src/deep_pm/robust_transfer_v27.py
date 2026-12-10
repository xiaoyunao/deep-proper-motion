"""Compare paired robust proper motions on frozen physical identities and exposures."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path
import argparse
import os

import duckdb
import numpy as np
import pandas as pd

from .astrometry import project, years
from .color_trial_v26 import colors, design, registration
from .continuous_reference import verify_directory
from .coordinate_metric import native_covariance, projected_covariance, fit_vector_motion
from .held_sky_v26 import calibration
from .io import digest,save_json
from .paired_reference_v27 import hashed,test_fold
from .paper_readout_v25 import verified
from .reference_visits_v26 import read
from .sdss_colour_cov_v26 import measured_colours, source_colour_draws
from .standard_motion import icrs_motion
from .stream_json import array_items
from .unified_selection_v27 import observing_night,photometric_visits,sdss_rows,source_photometry,target_mask


def transfer(xy,time,cov,groups_draws,center,delta,extra,baseline):
    model=fit_vector_motion(xy-delta,time,cov,2015.5)
    change=-np.einsum("pni,dni->dp",model.influence,groups_draws+extra)
    total=model.cov+np.cov(change,rowvar=False)
    state=icrs_motion(model.coeff[0],model.coeff[1],center,total)
    fast=baseline.coeff.T.ravel()-np.einsum("pni,ni->p",baseline.influence,delta)
    fast_pm=icrs_motion(fast[[0,2]],fast[[1,3]],center)["pm_icrs_masyr"]
    return np.array(state["pm_icrs_masyr"]),state["pm_error_masyr"],np.linalg.norm(np.array(fast_pm)-state["pm_icrs_masyr"])


@lru_cache(maxsize=2)
def calibration_models(base):
    found={}
    for flavor in ["original","quality","strict"]:
        proof=read(base/f"v2.7/public/v27_{flavor}_geometry_summary.json")
        for g in proof["groups"]:
            if g["status"]!="fit":
                continue
            comp=g["component"]
            path=base/f"v2.7/paired/{flavor}/component-{comp}.npz"
            if digest(path)!=g["solution"]:
                raise ValueError("Changed paired reference trial")
            with np.load(path,allow_pickle=False) as a:
                model={k:a[k] for k in a.files}
            root=base/f"v2.4/joint/reference/component-{comp:04d}/private_c0_unfiltered.npz"
            center,names,b,draw,_,graph=calibration(root)
            if graph!=g["graph"]:
                raise ValueError("Mixed calibration versions")
            found.setdefault(graph,dict(center=center,names=names,b=b,draw=draw,models={}))["models"][flavor]=model
    return found


def perturb(model,obs,zen,dc,chromatic):
    kinds=pd.Index(model["kinds"])
    code=kinds.get_indexer(obs.kind)
    group=pd.Index(model["groups"]).get_indexer(obs["group"])
    train=group>=0
    eligible=(code>=0)&np.isfinite(zen).all(1)&obs.refcolor.notna().to_numpy()
    eligible &= (obs.refcolor>=model["domain"][code,0])&(obs.refcolor<=model["domain"][code,1])
    tag="color" if chromatic else "null"
    delta=np.zeros((len(obs),2))
    shifts=np.zeros((48,len(obs),2))
    delta[train]=model[tag][group[train]]
    shifts[:,train]=model[tag+"_draw_delta"][:,group[train]]
    if chromatic:
        q=np.flatnonzero(eligible)
        offset=obs.refcolor.to_numpy()[q]-model["pivot"][code[q]]
        beta=model["beta"][code[q]]
        db=model["beta_draw_delta"][:,code[q]]
        delta[q]+=zen[q]*(offset*beta)[:,None]
        shifts[:,q]+=((beta+db)*dc[:,q]+db*offset)[:,:,None]*zen[q]
    return delta,shifts,int(eligible.sum()) if chromatic else 0


def target_index(base,origins):
    root=base/"v2.4/joint"
    w=base/"v2.6"
    roles=w/"identity/all-owners/calibration_roles.parquet"
    if digest(roles)!=read(roles.with_suffix(".json"))["file_sha256"]:
        raise ValueError("Changed training identity roles")
    q=root/"assessment/qso/private_final_spectral_pairing.parquet"
    verified(q,q.with_name("v24_spectral_pairing_summary.json"),"private_pair_sha256")
    s=root/"assessment/s82/private_pairs.parquet"
    verified(s,s.with_name("v24_stripe82_comparison_summary.json"),"pair_sha256")
    gps=w/"private_gps1_verified/matches.parquet"
    mh=w/"private_spectra/incremental_three.parquet"
    if digest(mh)!=read(w/"public/v26_matterhorn_strict_summary.json")["sha256"]:
        raise ValueError("Changed formal DESI counterparts")
    with duckdb.connect(str(root/"catalogue/catalogue.duckdb"),read_only=True) as db:
        db.register("origins",pd.DataFrame({"core":origins}))
        db.execute("SET threads=4")
        db.execute("""CREATE TEMP TABLE selected AS SELECT s.src,s.core,s.slot,s.member_sha256
                   FROM accepted s SEMI JOIN origins USING(core)
                   ANTI JOIN (SELECT physical_id FROM read_parquet(?) WHERE has_training OR reference_count>1) r
                   ON r.physical_id=s.member_sha256""",[str(roles)])
        data=db.execute("""WITH observed AS (
            SELECT CAST(ours_external AS BIGINT) AS src,reference_r AS mag,'QSO' AS sample,0.0 AS e,0.0 AS n,0.0 AS external_e,0.0 AS external_n FROM read_parquet(?)
            UNION ALL SELECT CAST(external AS BIGINT),reference_r,'QSO',0.0,0.0,0.0,0.0 FROM read_parquet(?)
            UNION ALL SELECT src,rmag,'GPS1+',pmxRA,pmxDE,e_pmxRA,e_pmxDE FROM read_parquet(?))
            SELECT DISTINCT s.core,s.slot,o.sample,o.mag,o.e,o.n,o.external_e,o.external_n FROM observed o JOIN selected s USING(src)
            WHERE mag>=21 AND mag<23 AND isfinite(e+n)
            UNION ALL SELECT s.core,s.slot,'HLC',r,pm_e,pm_n,p.se_e,p.se_n FROM read_parquet(?) p JOIN selected s
            ON p.origin_core=s.core AND p.origin_slot=s.slot WHERE r>=21 AND r<23 AND isfinite(pm_e+pm_n)""",
            [str(q),str(mh),str(gps),str(s)]).fetchdf()
    if data.duplicated(["core","slot","sample"]).any():
        raise ValueError("Nonunique comparison identity")
    return data


def one(task):
    base,entry,labels,archive,external=task
    root=base/"v2.4/joint"
    src=Path(entry["source"])
    core=entry["core"]
    folder=base/"v2.7/paired/pm"
    path=folder/(core+".parquet")
    if labels.empty:
        return []
    proof=root/"sources"/core/"v22_source_core_summary.json"
    file=proof.parent/"private_standard_motion.json.gz"
    if digest(file)!=read(proof)["private_output_sha256"][file.name] or digest(verify_directory(src,("detections.csv",)))!=entry["source_receipt_sha256"]:
        raise ValueError("Wrong fixed member list or measurement file")
    wanted=set(labels.slot)
    sources={i:row for i,row in enumerate(array_items(file)) if i in wanted}
    if len(sources)!=len(wanted):
        raise ValueError("Unknown physical source")
    frame=fit_sources(base,src,core,sources,labels,archive,external)
    frame.to_parquet(path,index=False)
    return [path] if len(frame) else []


def fit_sources(base,src,core,sources,labels,archive,external, *, models=None, unified=False):
    ids={k for row in sources.values() for k in row["detection_ids"]}
    columns=["detection_id","ra_deg","dec_deg","survey","instrument","band","exposure_id","color","observation_time","sigma_east_mas","sigma_north_mas","quality_flags","magnitude","magnitude_error"]
    data=pd.concat([c[c.detection_id.isin(ids)] for c in pd.read_csv(src/"detections.csv",usecols=columns,chunksize=200000)]).set_index("detection_id",verify_integrity=True)
    photo=measured_colours(data.index[data.survey.eq("SDSS")],archive)
    data["psf_ri"]=photo.ri.reindex(data.index)
    native=sdss_rows(data.index[data.survey.eq("SDSS")],archive)
    data["admitted"]=target_mask(data.reset_index(),native)
    late_r=data.survey.eq("NSC")&data.band.eq("r")&data.magnitude_error.gt(0)&data.magnitude.between(-10,50)
    data["select_r"]=data.magnitude.where(late_r)
    if len(native):
        early=data.survey.eq("SDSS")
        data.loc[early,"select_r"]=native.r.where(native.er.gt(0)&native.r.between(-10,50)).reindex(data.index[early]).to_numpy()
    if unified:
        data["det_index"]=np.arange(len(data))
        photometry=photometric_visits(data.reset_index(),native)
    graphs=calibration_models(base) if models is None else models
    result=[]
    for graph,g in graphs.items():
        members=[]
        for slot,row in sources.items():
            if graph!=row["reference_model_sha256"]:
                continue
            f=data.loc[row["detection_ids"]].copy()
            f["reference"]=slot
            f["group"]=row["physical_groups"]
            members.append(f)
        if not members:
            continue
        f,zen=design(pd.concat(members).reset_index(),g["center"])
        for slot,ix in f.groupby("reference").indices.items():
            obs=f.iloc[ix]
            row=sources[slot]
            idx=g["names"].get_indexer(obs["group"])
            if (idx<0).any():
                raise ValueError("Unsolved group in closed sample")
            cov=projected_covariance(obs.ra_deg,obs.dec_deg,g["center"],native_covariance(obs[["sigma_east_mas","sigma_north_mas"]].to_numpy(),50.))
            xy=project(obs.ra_deg,obs.dec_deg,g["center"])-g["b"][idx]
            time=years(obs.observation_time)
            b=fit_vector_motion(xy,time,cov,2015.5)
            old=np.asarray(row["pm_icrs_masyr"])
            np.testing.assert_allclose(icrs_motion(b.coeff[0],b.coeff[1],g["center"])["pm_icrs_masyr"],old,atol=1e-5,rtol=1e-8)
            admitted=obs.admitted.to_numpy(bool)
            adopted_mag=None
            if unified:
                indices=obs.det_index.to_numpy()
                adopted_mag=source_photometry(photometry,indices,indices[admitted])["select_mag"]
                if adopted_mag is None or not 21<=adopted_mag<23:
                    continue
            if not admitted.all():
                ix=ix[admitted]
                obs=f.iloc[ix].copy()
                obs["refcolor"]=colors(obs)
                xy,time,cov,idx=xy[admitted],time[admitted],cov[admitted],idx[admitted]
                if len(time)<2 or np.ptp(time)<=0:
                    continue
                b=fit_vector_motion(xy,time,cov,2015.5)
            early=obs.survey.eq("SDSS").to_numpy()
            r=obs.select_r[~early].dropna()
            if r.empty:
                r=obs.select_r[early].dropna()
            if not unified and not r.empty and r.median()>=23.5:
                continue
            base_common=-np.einsum("pni,dni->dp",b.influence,g["draw"][idx].transpose(1,0,2))
            real_base=icrs_motion(b.coeff[0],b.coeff[1],g["center"],b.cov+np.cov(base_common,rowvar=False))
            color=source_colour_draws(photo.reindex(obs.loc[early,"detection_id"]),np.random.default_rng(hashed(core+str(slot))%2**64))
            dc=np.zeros((48,len(obs))) if color is None else (color[1]-color[0])[:,np.where(early,0,1)]
            influence=np.linalg.norm(b.influence[[1,3]],axis=(0,2))
            if early.any():
                early_run=obs.loc[early,"exposure_id"].iloc[np.argmax(influence[early])]
            else:
                early_run=observing_night(obs).iloc[np.argmax(influence)]
            outputs=[("C0",real_base["pm_icrs_masyr"],real_base["pm_error_masyr"],0.,0)]
            for flavor,m in g["models"].items():
                for chromatic in (False,True):
                    delta,extra,supported=perturb(m,obs,zen[ix],dc,chromatic)
                    motion,error,difference=transfer(xy,time,cov,g["draw"][idx].transpose(1,0,2),g["center"],delta,extra,b)
                    outputs.append((flavor+("/DCR" if chromatic else "/base"),motion,error,difference,supported))
            for label in labels[labels.slot.eq(slot)].itertuples():
                for tag,motion,err,h_diff,n in outputs:
                    result.append(dict(core=core,slot=slot,external=external,run=early_run,sample=label.sample,mag=adopted_mag if unified else label.mag,model=tag,
                        east=motion[0]-label.e,north=motion[1]-label.n,se_e=err[0],se_n=err[1],h_difference=h_diff,
                        native_removed=int((~admitted).sum()),select_mag=None if r.empty else float(r.median()),chromatic_visits=n,measured_colors=color is not None,
                        external_e=label.external_e,external_n=label.external_n,sdss_runs=obs.loc[early,"exposure_id"].nunique(),
                        is_joint_multi=bool(early.any() and (~early).any() and len(obs)>2),
                        chromatic_support=bool(obs.kind.isin(["APO/r","DECam/g","DECam/r"]).any()),
                        has_decam=bool(obs.kind.isin(["DECam/g","DECam/r","DECam/VR"]).any()),
                        has_north=bool(obs.kind.str.startswith(("90Prime/","Mosaic3/"),na=False).any())))
    return pd.DataFrame(result)


def run(base,archive,workers):
    root=base/"v2.4/joint"
    entries=read(root/"registration/private_full_coordinate_plan.json")["cores"]
    original=registration(entries)
    names={e["core"] for e in original}
    extra=sorted((e for e in entries if e["core"] not in names and test_fold(e["core"])==0),key=lambda e:hashed(e["core"]))[:128]
    entries=original+extra
    pairs=target_index(base,[e["core"] for e in entries])
    by={key:g for key,g in pairs.groupby("core")}
    work=base/"v2.7/paired/pm"
    work.mkdir(exist_ok=True,parents=True)
    tasks=[(base,e,by[e["core"]],archive,e["core"] not in names) for e in entries if e["core"] in by]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        paths=[p for output in pool.map(one,tasks,chunksize=1) for p in output]
    from .transfer_statistics_v27 import report
    report(base,pd.concat([pd.read_parquet(p) for p in paths]),len(pairs))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    p=argparse.ArgumentParser()
    p.add_argument("archive",type=Path)
    p.add_argument("--workers",type=int,default=10)
    a=p.parse_args()
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",a.archive,a.workers)
