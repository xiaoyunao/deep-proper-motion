"""Paired full-2D local color trial with a fixed external reference boundary."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import lsmr

from .astrometry import project, unproject, years
from .exposure_catalogues import inside
from .continuous_reference import verify_directory
from .coordinate_metric import fit_vector_motion, native_covariance, projected_covariance
from .dcr_geometry import zenith_vectors
from .full_coordinate_sources import reference_context, saved_reference_response
from .held_motion_v25 import feature
from .io import digest, save_json
from .paper_readout_v25 import BASELINE, CLOSURE, verified
from .standard_motion import icrs_motion
from .stream_json import array_items


def bounded(frame, covariance, feature_vector, free, seed):
    """Profile identical two-axis positions and physical-group offsets in both models."""
    idx, refs=pd.factorize(frame.reference,sort=True)
    gp=pd.Index(free).get_indexer(frame["group"])
    off=2*len(refs)
    n=len(frame)
    y=frame[["east","north"]].to_numpy()
    origin=pd.DataFrame(y).groupby(idx).transform("median").to_numpy()
    white=np.linalg.inv(np.linalg.cholesky(covariance))
    wy=np.einsum("nij,nj->ni",white,y-origin).ravel()
    wf=np.einsum("nij,nj->ni",white,feature_vector).ravel()
    row=[];col=[];vals=[]
    for a in range(2):
        for b in range(a+1):
            row.extend(2*np.arange(n)+a);col.extend(2*idx+b);vals.extend(white[:,a,b])
            active=gp>=0
            row.extend(2*np.flatnonzero(active)+a);col.extend(off+2*gp[active]+b);vals.extend(white[active,a,b])
    design=csr_matrix((vals,(row,col)),shape=(2*n,off+2*len(free)))

    def solve(weight, mode):
        root=np.repeat(np.sqrt(weight),2)
        basis=design.multiply(root[:,None]).tocsr()
        mx=np.sqrt(np.asarray(basis.power(2).sum(axis=0)).ravel())
        scale=np.divide(1,mx,out=np.ones_like(mx),where=mx>0)
        normalized=basis.multiply(scale).tocsr()
        def project_target(vector):
            rhs=vector*root
            ans=lsmr(normalized,rhs,atol=1e-9,btol=1e-9,maxiter=2800)
            if ans[1] not in (0,1,2,4,5):
                raise RuntimeError("Color trial normal equations did not converge")
            coef=ans[0]*scale
            return coef,rhs-basis@coef
        beta=0.
        coef,res=project_target(wy)
        if mode:
            f_coef,f_res=project_target(wf)
            den=f_res@f_res
            if den<1e-10:
                raise ValueError("Indistinguishable local color mode")
            beta=(f_res@res)/den
            coef-=f_coef*beta
        return coef[off:].reshape(-1,2),float(beta),wy-design@coef-wf*beta

    draws=np.random.default_rng(seed).exponential(size=(48,len(refs)))
    models=[]
    for mode in (False,True):
        weight=np.ones(n)
        for _ in range(6):
            points,beta,res=solve(weight,mode)
            weight=np.minimum(1,6/(4+np.sum(res.reshape(-1,2)**2,axis=1)))
        points,beta,_=solve(weight,mode)
        perturbed=[solve(weight*d[idx],mode)[:2] for d in draws]
        changes=np.stack([np.r_[o.ravel(),b] for o,b in perturbed])
        models.append(dict(offset=points,beta=beta,draws=changes))
    return models


def features(frame,center):
    p=np.zeros((len(frame),2))
    for _,ix in frame.groupby("reference",sort=False).indices.items():
        f=frame.iloc[ix]
        good=f.survey.eq("SDSS") & f.color.between(-1,4)
        if good.any():p[ix]=feature(f,center,float(f.loc[good,"color"].median()))
    return p


def prepare_columns(data):
    for k in ("zenith_icrs_x","zenith_icrs_y","zenith_icrs_z"):data[k]=np.nan
    decam=data.instrument.astype(str).str.lower().isin(["c4d","decam"])&data.band.eq("g")
    if decam.any():
        from astropy.time import Time
        epochs,ix=np.unique(data.loc[decam,"observation_time"],return_inverse=True)
        vectors=zenith_vectors(Time(epochs,format="mjd",scale="tt").utc.mjd)
        data.loc[decam,["zenith_icrs_x","zenith_icrs_y","zenith_icrs_z"]]=vectors[ix]
    return data


def predict(m, base_state, delta, center, observed):
    correction=-np.einsum("pni,ni->p",m,delta)
    current=base_state+correction
    return icrs_motion(current[[0,2]],current[[1,3]],center)["pm_icrs_masyr"]-observed


def core(task):
    root,work,entry,targets=task
    label=entry["core"];out=work/"private_dcr_pair"/label
    out.mkdir(parents=True,exist_ok=True)
    source=Path(entry["source"])
    ref=root/"input"/label
    refpath=ref/"reference.parquet"
    if digest(refpath)!=json.loads((ref/"v22_reference_input_core_summary.json").read_text())["parquet_sha256"]:
        raise ValueError("Changed reference shard")
    graph=root/"reference/component-0000/private_c0_unfiltered.npz"
    center,offsets,_,_,sha=reference_context(str(graph))
    frame=pd.read_parquet(refpath)
    frame=frame.loc[frame["group"].isin(offsets)].copy()
    if not len(frame):return dict(available=False,why="no_primary_groups")
    active=frame.loc[~frame.is_holdout].groupby("group").reference.nunique().sort_values(ascending=False,kind="stable")
    trained=active.loc[active.ge(35)]
    if not len(trained):return dict(available=False,why="no_training_group")
    path=root/"sources"/label/"private_standard_motion.json.gz"
    p=path.parent/"v22_source_core_summary.json"
    if digest(path)!=json.loads(p.read_text())["private_output_sha256"][path.name]:
        raise ValueError("Changed frozen source state")
    wanted={i:r for i,r in enumerate(array_items(path)) if i in targets and r["reference_model_sha256"]==sha}
    labels=set(frame.detection_id)
    labels.update(k for row in wanted.values() for k in row["detection_ids"])
    if digest(verify_directory(source,("detections.csv",)))!=entry["source_receipt_sha256"]:
        raise ValueError("Changed photometry/epochs")
    fields=["detection_id","ra_deg","dec_deg","sigma_east_mas","sigma_north_mas","observation_time",
            "instrument","band","color","survey","exposure_id"]
    data=pd.concat([p.loc[p.detection_id.isin(labels)] for p in pd.read_csv(
        source/"detections.csv",usecols=fields,chunksize=160000)],ignore_index=True)
    if len(data)!=len(labels):
        raise ValueError("Missing frozen calibration or validation measurement")
    data=prepare_columns(data)
    geometry=data.drop(columns=["ra_deg","dec_deg","exposure_id"])
    frame=frame.merge(geometry,on="detection_id",validate="one_to_one")
    groups=frame.loc[frame.instrument.astype(str).str.lower().isin(["c4d","decam"]) & frame.band.eq("g"),"group"].unique()
    free=[g for g in trained.index if g in groups][:4]
    if not free:return dict(available=False,why="no_free_decam_g")
    frame[["east","north"]]=project(frame.ra_deg,frame.dec_deg,center)-np.asarray([offsets[g][0] for g in frame["group"]])
    train=frame.loc[~frame.is_holdout].copy()
    tied=train.assign(free=train["group"].isin(free)).groupby("reference").free.agg(["any","all"])
    choices=sorted(tied.index[tied["any"]&~tied["all"]],key=lambda q:sha256(("dcr-dec08:"+q).encode()).digest())[:1200]
    train=train.loc[train.reference.isin(choices)].reset_index(drop=True)
    if len(choices)<60:return dict(available=False,why="insufficient_boundary_support")
    free=[g for g in free if g in set(train["group"])]
    c=projected_covariance(train.ra_deg,train.dec_deg,center,native_covariance(train[["sigma_e","sigma_n"]].to_numpy()))
    f=features(train,center)*train["group"].isin(free).to_numpy()[:,None]
    if np.count_nonzero(f)<80:return dict(available=False,why="insufficient_projected_color")
    settings=np.array(free)
    models=bounded(train,c,f,free,251208)
    for model in models:
        model["mapping"]=dict(zip(free,model["offset"]))
    pass_through=np.zeros(2)
    def deltas(group, f):
        return [np.asarray([m["mapping"].get(g,pass_through) for g in group])+m["beta"]*f for m in models]
    records=[]
    held=frame.loc[frame.is_holdout].groupby("reference",sort=False)
    for target,g in held:
        keys=g["group"].to_numpy()
        covered=g["group"].isin(free).to_numpy()
        t=years(g.observation_time)
        if not covered.any() or not g.survey.eq("SDSS").any() or np.ptp(t)<5:
            continue
        xy=g[["east","north"]].to_numpy()
        if not inside(*unproject(np.median(xy,axis=0),center)[0],entry["spec"]):
            continue
        cov=projected_covariance(g.ra_deg,g.dec_deg,center,native_covariance(g[["sigma_e","sigma_n"]].to_numpy()))
        motion=fit_vector_motion(xy,t,cov,2015.5)
        state=motion.coeff.T.ravel()
        f=features(g,center)*covered[:,None]
        actual=icrs_motion(state[[0,2]],state[[1,3]],center)["pm_icrs_masyr"]
        records.append(["galaxy",0,*actual,*predict(motion.influence,state,deltas(keys,f)[0],center,0),
                        *predict(motion.influence,state,deltas(keys,f)[1],center,0)])
    data=data.set_index("detection_id",drop=False)
    for i,row in wanted.items():
        group=np.array(row["physical_groups"])
        cover=np.isin(group,free)
        if not cover.any():
            continue
        obs=data.loc[row["detection_ids"]]
        g=obs.loc[obs.survey.eq("SDSS")&obs.color.between(-1,4),"color"]
        if not len(g):
            continue
        x=feature(obs,center,float(g.median()))*cover[:,None]
        t=years(obs.observation_time)
        sig=np.hypot(obs[["sigma_east_mas","sigma_north_mas"]].to_numpy(),50.)
        h,_=saved_reference_response(row,obs,t,sig)
        state=np.array(row["tangent_state"])
        dm=deltas(group,x)
        for name,mag,e,n in targets[i]:
            truth=np.array([e,n])
            records.append([name,mag,*(np.array(row["pm_icrs_masyr"])-truth),
                            *predict(h,state,dm[0],center,truth),*predict(h,state,dm[1],center,truth)])
    np.savez_compressed(out/"private_fit.npz",free=settings,coeff=np.stack([m["draws"] for m in models]),
                        masses=np.array([m["beta"] for m in models]))
    save_json(out/"private_eval.json",dict(data=records, closure=CLOSURE))
    return dict(available=True,free_groups=len(free),train_refs=len(choices),records=records,beta=models[1]["beta"],
                beta_se=float(np.std(models[1]["draws"][:,-1],ddof=1)))


def metric(values):
    if len(values)<5:return dict(n=len(values))
    med=np.median(values,axis=0)
    return dict(n=len(values),median=med.tolist(),nmad=(1.4826*np.median(abs(values-med),axis=0)).tolist(),
                p68=float(np.quantile(np.linalg.norm(values,axis=1),.68)),
                above_20=int((np.linalg.norm(values,axis=1)>20).sum()))


def run(base, work, workers):
    root=base/"joint"
    if digest(root/"catalogue/v22_catalogue_ownership_summary.json")!=CLOSURE:
        raise ValueError("Wrong science closure")
    plan=json.loads((root/"registration/private_full_coordinate_plan.json").read_text())
    # Fixed observations, with additional S82 centres selected by actual sky geometry.
    universe=plan["cores"]
    stripe=[e for e in universe if abs(np.mean(e["spec"]["dec"]))<=1 and abs((np.mean(e["spec"]["ra"])+180)%360-180)<48]
    select={e["core"]:e for e in [*(universe[i] for i in np.linspace(0,len(universe)-1,12,dtype=int)),
                                 *(stripe[i] for i in np.linspace(0,len(stripe)-1,4,dtype=int))]}
    q=root/"assessment/qso/private_final_spectral_pairing.parquet"
    verified(q,q.with_name("v24_spectral_pairing_summary.json"),"private_pair_sha256")
    h=root/"assessment/s82/private_pairs.parquet"
    verified(h,h.with_name("v24_stripe82_comparison_summary.json"),"pair_sha256")
    qso=pd.read_parquet(q,columns=["reference_r","core","slot"]).dropna()
    star=pd.read_parquet(h,columns=["r","origin_core","origin_slot","pm_e","pm_n"]).dropna()
    qso=qso.loc[qso.core.isin(select)&qso.reference_r.between(21,23,inclusive="left")]
    star=star.loc[star.origin_core.isin(select)&star.r.between(21,23,inclusive="left")]
    targets={k:{} for k in select}
    for r in qso.itertuples():targets[r.core].setdefault(int(r.slot),[]).append(("QSO",r.reference_r,0.,0.))
    for r in star.itertuples():targets[r.origin_core].setdefault(int(r.origin_slot),[]).append(("HLC",r.r,r.pm_e,r.pm_n))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        summaries=list(pool.map(core,[(root,work,e,targets[k]) for k,e in select.items()]))
    comparisons={}
    data=[r for summary in summaries if summary["available"] for r in summary["records"]]
    for tag in ("galaxy","QSO","HLC"):
        for lo in ([0] if tag=="galaxy" else [21,22]):
            v=np.asarray([r[2:] for r in data if r[0]==tag and lo<=r[1]<lo+1],dtype=float).reshape(-1,6)
            models=("M0","boundary_control","M1")
            segments=[np.asarray([r[2:] for r in x.get("records",[]) if r[0]==tag and lo<=r[1]<lo+1],dtype=float).reshape(-1,6)
                      for x in summaries]
            medians=[np.abs(np.median(rows,axis=0)) for rows in segments if len(rows)>=30]
            comparisons[f"{tag}_{lo}"]=dict(
                **{name:metric(v[:,2*i:2*i+2]) for i,name in enumerate(models)},
                spatial_core_count=len(medians),
                region_abs_zero_P90={name:np.quantile(medians,.90,axis=0)[2*i:2*i+2].tolist()
                                     for i,name in enumerate(models)} if len(medians)>=5 else {})
    save_json(work/"public/v25_bounded_dcr_summary.json",dict(baseline=BASELINE,closure_sha256=CLOSURE,
        selected_cores=len(select),accepted_cores=sum(s["available"] for s in summaries),
        exits=dict(Counter(s["why"] for s in summaries if not s["available"])),
        coefficients=[{k:v for k,v in s.items() if k!="records"} for s in summaries if s["available"]],
        comparisons=comparisons,slurm_job=os.environ["SLURM_JOB_ID"],
        scope="Bounded conditional experiment. Original external reference offsets fixed. Both local alternatives solve identical two-axis GLS group/position geometry. Forty-eight synchronized identity draws propagate local coefficient/offset cross-covariance; no full-graph or color measurement covariance claimed."))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("base",type=Path);p.add_argument("work",type=Path)
    p.add_argument("--workers",type=int,default=4)
    a=p.parse_args()
    if not os.getenv("SLURM_JOB_ID") or not 1<=a.workers<=int(os.environ["SLURM_CPUS_PER_TASK"]):
        p.error("Use assigned Slurm CPUs")
    run(a.base,a.work,a.workers)
