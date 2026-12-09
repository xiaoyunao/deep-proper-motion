"""Fixed-member transfer of colour displacements to measured proper motions."""
from collections import defaultdict
from hashlib import sha256
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from .astrometry import years
from .color_trial_v26 import design, registration
from .continuous_reference import reference_frame, verify_directory
from .exposure_catalogues import coordinates
from .full_coordinate_sources import saved_reference_response
from .io import digest, save_json
from .paper_readout_v25 import verified
from .reference_visits_v26 import optional_input, published_ri, read
from .standard_motion import icrs_motion
from .sdss_colour_cov_v26 import measured_colours, source_colour_draws
from .held_sky_v26 import calibration
from .stream_json import array_items


@lru_cache(maxsize=4)
def models(base):
    work=base/"v2.6"
    proof=read(work/"public/v26_colour_geometry_summary.json")
    out={}
    for row in proof["groups"]:
        if row["status"]!="fit":
            continue
        component=row["component"]
        path=work/f"private_colour/component-{component}.npz"
        if digest(path)!=row["solution"]:
            raise ValueError("Changed physical colour fit")
        with np.load(path) as d:
            values={k:d[k] for k in d.files}
        values["center"]=reference_frame(base/f"v2.4/joint/reference/component-{component:04d}/private_c0_unfiltered.npz")
        values["index"]=pd.Index(values["groups"])
        values["graph_path"]=base/f"v2.4/joint/reference/component-{component:04d}/private_c0_unfiltered.npz"
        out[row["graph"]]=values
    return out


def one(task):
    base,entry,targets=task
    root=base/"v2.4/joint"
    name=entry["core"]
    path=root/"sources"/name/"private_standard_motion.json.gz"
    source=Path(entry["source"])
    folder=base/"v2.6/private_colour/pm"
    dest=folder/(name+".parquet")
    proof=dest.with_suffix(".json")
    signature=read(path.parent/"v22_source_core_summary.json")["private_output_sha256"][path.name]
    ticket=[entry["source_receipt_sha256"],signature,digest(base/"v2.6/public/v26_colour_geometry_summary.json"),digest(Path(__file__))]
    if proof.exists():
        r=read(proof)
        if r["ticket"]!=ticket or digest(dest)!=r["sha"] or digest(folder/(name+".band.parquet"))!=r["band_sha"]:
            raise ValueError("Incompatible transfer sample")
        return
    if digest(path)!=signature:
        raise ValueError("Wrong frozen source states")
    if digest(verify_directory(source,("detections.csv",)))!=ticket[0]:
        raise ValueError("Wrong ground/DR3 inputs")
    model=models(base)
    selected={}
    bright=[]
    bright_slots=[]
    for i,row in enumerate(array_items(path)):
        if row["reference_model_sha256"] not in model:
            continue
        if i in targets:
            selected[i]=row
        # Select ground sources by observable photometry before looking at DR3.
        if row["magnitude"] is not None and 15<row["magnitude"]<19.5:
            bright.append([*row["position_deg"],*row["pm_icrs_masyr"]])
            bright_slots.append(i)
    gaia=(pd.read_csv(source/"validation/gaia.csv",low_memory=False)
          if optional_input(source,"validation/gaia.csv") else pd.DataFrame())
    necessary=["ra","dec","pmra","pmdec","ref_epoch","ruwe","pmra_error","pmdec_error","phot_g_mean_mag"]
    has_dr3=all(c in gaia for c in necessary)
    if has_dr3 and bright:
        g=gaia.dropna(subset=necessary)
        g=g.loc[g.ruwe.lt(1.4)&g.phot_g_mean_mag.lt(20)&g.pmra_error.lt(.5)&g.pmdec_error.lt(.5)].reset_index(drop=True)
        if len(g):
            # Half a year from DR3 to the ground epoch; use local tangent velocity.
            ra=np.deg2rad(g.ra.to_numpy()); u=coordinates(g.ra,g.dec)
            east=np.stack([-np.sin(ra),np.cos(ra),np.zeros(len(g))],axis=1)
            north=np.cross(u,east)
            xyz=u+np.deg2rad((2015.5-g.ref_epoch.to_numpy())/3600000.)[:,None]*(g.pmra.to_numpy()[:,None]*east+g.pmdec.to_numpy()[:,None]*north)
            xyz/=np.linalg.norm(xyz,axis=1)[:,None]
            b=np.asarray(bright); bsky=coordinates(b[:,0],b[:,1])
            distance,near=cKDTree(xyz).query(bsky,k=2)
            inv,reverse=cKDTree(bsky).query(xyz,k=2)
            rad=180*3600/np.pi
            first=near[:,0]
            ok=(distance[:,0]*rad<.5)&((distance[:,1]-distance[:,0])*rad>.3)&(reverse[first,0]==np.arange(len(first)))&((inv[first,1]-inv[first,0])*rad>.3)
            take={}
            for j in np.flatnonzero(ok):
                k=bright_slots[j]; other=g.iloc[first[j]]
                take[k]=("DR3",float(other.phot_g_mean_mag),float(other.pmra),float(other.pmdec))
            for k,row in enumerate(array_items(path)):
                if k in take:
                    targets.setdefault(k,[]).append(take[k])
                    selected[k]=row
    ids={d for r in selected.values() for d in r["detection_ids"]}
    cols=["detection_id","ra_deg","dec_deg","exposure_id","survey","instrument","band","observation_time","sigma_east_mas","sigma_north_mas","color"]
    diagnostics=["magnitude","fwhm","morphology","nchild"]
    data=pd.concat([c[c.detection_id.isin(ids)] for c in pd.read_csv(
        source/"detections.csv",usecols=lambda c:c in cols or c in diagnostics,
        chunksize=130000,low_memory=False)],ignore_index=True)
    for c in diagnostics:
        if c not in data:
            data[c]=np.nan
    archive=os.environ.get("DPM_SDSS_SAS")
    ri,_=published_ri(source,data.loc[data.survey.eq("SDSS"),"detection_id"],archive)
    data["psf_ri"]=data.detection_id.map(ri)
    phot_errors=measured_colours(data.loc[data.survey.eq("SDSS"),"detection_id"],archive) if archive else None
    data=data.set_index("detection_id",verify_integrity=True)
    output=[]
    by_band=[]
    for graph,m in model.items():
        rows={k:r for k,r in selected.items() if r["reference_model_sha256"]==graph}
        if not rows:
            continue
        pieces=[]
        for k,r in rows.items():
            part=data.loc[r["detection_ids"]].copy()
            part["reference"]=k
            part["group"]=r["physical_groups"]
            pieces.append(part)
        f,zen=design(pd.concat(pieces).reset_index(),m["center"])
        ix=m["index"].get_indexer(f["group"])
        col=pd.Index(m["kinds"]).get_indexer(f.kind)
        supported=(col>=0)&np.isfinite(zen).all(axis=1)&np.isfinite(f.refcolor)
        supported &= (f.refcolor.to_numpy()>=m["domain"][col,0])&(f.refcolor.to_numpy()<=m["domain"][col,1])
        delta=np.zeros_like(zen)
        delta[supported]=zen[supported]*(m["beta"][col[supported]]*(f.refcolor.to_numpy()[supported]-m["pivot"][col[supported]]))[:,None]
        ctrl=np.zeros_like(zen);alt=delta.copy()
        active=ix>=0
        ctrl[active]=m["null"][ix[active]]
        alt[active]+=m["color"][ix[active]]
        early_mask=f.survey.eq("SDSS")
        covariates=pd.DataFrame(index=f.index)
        for output_col,input_col,mask,low,high in (
            ("r_sdss","magnitude",early_mask,10,35), ("gi","color",early_mask,-1,4),
            ("seeing","fwhm",~early_mask,.1,15), ("shape","morphology",~early_mask,0,1),
            ("airmass","airmass_geometry",~early_mask,1,5), ("nchild","nchild",early_mask,0,100),
        ):
            values=pd.to_numeric(f[input_col],errors="coerce")
            covariates[output_col]=values.where(mask & values.between(low,high))
        per_source=covariates.groupby(f.reference).median()
        for k,indices in f.groupby("reference").indices.items():
            row=rows[k]
            obs=f.iloc[indices]
            h,order=saved_reference_response(row,obs,years(obs.observation_time),np.hypot(obs[["sigma_east_mas","sigma_north_mas"]].to_numpy(),50.))
            state=np.asarray(row["tangent_state"])
            positions=[]
            jacobians=[]
            for correction in (ctrl,alt):
                new=state-np.einsum("pni,ni->p",h,correction[indices][order])
                state_out=icrs_motion(new[[0,2]],new[[1,3]],m["center"])
                positions.append(state_out["pm_icrs_masyr"])
                jacobians.append(state_out["state_jacobian"][[1,3]])
            early=obs.survey.eq("SDSS").to_numpy()[order]
            j_pm=icrs_motion(state[[0,2]],state[[1,3]],m["center"])["state_jacobian"][[1,3]]
            h_pm=np.einsum("ab,bni->ani",j_pm,h)
            strength=np.linalg.norm(h_pm[:,early,:],axis=(0,2))
            run=obs.exposure_id.to_numpy()[order][early][np.argmax(strength)]
            ordered=indices[order]
            mcol=col[ordered]
            usable=supported[ordered]
            spans=years(obs.observation_time)
            span=float(np.ptp(spans))
            for band_index in np.unique(mcol[usable]):
                take=usable & (mcol==band_index)
                motion=-np.einsum("pni,ni->p",h_pm[:,take],delta[ordered][take])
                for label,bmag,_,_ in targets[k]:
                    by_band.append((label,bmag,run,int(row["information"]["sdss_physical_runs"]),span,
                                    str(m["kinds"][band_index]),int(take.sum()),*motion))
            directions=zen[ordered].copy()
            directions[~usable]=0.
            dc=np.zeros((48,len(order)))
            photo_cov=np.full((2,2),np.nan)
            colour_complete=not usable.any()
            if phot_errors is not None:
                rng=np.random.default_rng(int.from_bytes(sha256(f"v26-phot:{name}:{k}".encode()).digest()[:8],"big"))
                measurements=phot_errors.reindex(obs.iloc[order].loc[early,"detection_id"])
                measured=source_colour_draws(measurements,rng)
                if measured is not None:
                    central,photo_draws=measured
                    dc=(photo_draws-central)[:,np.where(early,0,1)]
                    slope=np.where(mcol>=0,m["beta"][mcol],0.)
                    dp=-np.einsum("pni,ni,dn,n->dp",h,directions,dc,slope)
                    photo_cov=np.cov(dp@jacobians[1].T,rowvar=False)
                    colour_complete=True
            propagated=[np.nan]*4
            common_pm=None
            if "beta_draw_delta" in m:
                _,graph_names,graph_zero,graph_draws,_,_=calibration(m["graph_path"])
                orig=graph_names.get_indexer(f["group"].to_numpy()[ordered])
                if min(orig)<0:
                    raise ValueError("Target contains an unknown frozen calibration group")
                orig_draw=(graph_draws[orig]-graph_zero[orig,None,:]).transpose(1,0,2)
                local=ix[ordered]
                active=local>=0
                predictor=np.where(usable,f.refcolor.to_numpy()[ordered]-m["pivot"][mcol],0.)
                beta=m["beta"][mcol]
                dbeta=m["beta_draw_delta"][:,mcol]
                for mi,(draw_name,jac) in enumerate(zip(["null_draw_delta","color_draw_delta"],jacobians)):
                    shifts=orig_draw.copy()
                    shifts[:,active,:]+=m[draw_name][:,local[active],:]
                    if mi==1:
                        diff=dbeta*predictor[None,:]+(beta[None,:]+dbeta)*dc
                        shifts+=diff[:,:,None]*directions[None,:,:]
                    state_response=-np.einsum("pni,dni->dp",h,shifts)
                    pm_response=state_response@jac.T
                    total=jac@np.asarray(row["independent_tangent_covariance"])@jac.T+np.cov(pm_response,rowvar=False)
                    if np.linalg.eigvalsh(total).min()<=0:
                        raise ValueError("Non-positive propagated PM covariance")
                    propagated[mi*2:mi*2+2]=np.sqrt(np.diag(total)).tolist()
                    if mi:
                        common_pm=pm_response.astype(np.float32).ravel()
            diagnostics=[*row["position_deg"],span,*per_source.loc[k]]
            for sample,mag,e,n in targets[k]:
                truth=np.array([e,n])
                ew,ns=row["pm_error_masyr"]
                output.append([sample,mag,run,int(row["information"]["sdss_physical_runs"]),bool(supported[indices].any()),
                               *(np.array(row["pm_icrs_masyr"])-truth),*(positions[0]-truth),*(positions[1]-truth),ew,ns,photo_cov[0,0],photo_cov[0,1],photo_cov[1,1],*propagated,colour_complete,graph,common_pm,*diagnostics])
    pd.DataFrame(output,columns=["sample","mag","run","runs","supported","e0","n0","ec","nc","e1","n1","se","sn","colour_var_e","colour_cov_en","colour_var_n","null_se","null_sn","alt_se","alt_sn","target_colour_complete","graph","candidate_draws","ra","dec","span","r_sdss","gi","seeing","shape","airmass","nchild"]).to_parquet(dest,index=False)
    contribution=folder/(name+".band.parquet")
    pd.DataFrame(by_band,columns=["sample","mag","run","run_count","span","kind","visits","e","n"]).to_parquet(contribution,index=False)
    save_json(proof,dict(ticket=ticket,sha=digest(dest),band_sha=digest(contribution),rows=len(output),bright_schema=has_dr3))


def run(base):
    root=base/"v2.4/joint"
    selected=registration(read(root/"registration/private_full_coordinate_plan.json")["cores"])
    work=base/"v2.6"
    folder=work/"private_colour/pm"
    folder.mkdir(exist_ok=True,parents=True)
    targets=defaultdict(dict)
    for label,sub,name,receipt,field,cols in [
        ("QSO","qso","private_final_spectral_pairing","v24_spectral_pairing_summary","private_pair_sha256",["reference_r","core","slot"]),
        ("HLC","s82","private_pairs","v24_stripe82_comparison_summary","pair_sha256",["r","origin_core","origin_slot","pm_e","pm_n"])]:
        d=root/"assessment"/sub
        path=d/(name+".parquet")
        verified(path,d/(receipt+".json"),field)
        frame=pd.read_parquet(path,columns=cols).dropna()
        frame=frame.loc[frame[cols[1]].isin([e["core"] for e in selected])&frame[cols[0]].between(21,23,inclusive="left")]
        for mag,core,slot,*truth in frame.itertuples(index=False,name=None):
            targets[core].setdefault(int(slot),[]).append((label,mag,*(truth or [0,0])))
    with ProcessPoolExecutor(max_workers=min(10,int(os.environ["SLURM_CPUS_PER_TASK"]))) as pool:
        for _ in pool.map(one,[(base,e,targets[e["core"]]) for e in selected]):
            pass
    data=pd.concat([pd.read_parquet(folder/(e["core"]+".parquet")).assign(core=e["core"]) for e in selected],ignore_index=True)
    summary={}
    for label,limits in [("DR3",[(0,20)]),("QSO",[(21,22),(22,23)]),("HLC",[(21,22),(22,23)])]:
        for lo,hi in limits:
            g=data[data["sample"].eq(label)&data.mag.between(lo,hi,inclusive="left")]
            if not len(g):
                continue
            key=f"{label}/{lo}-{hi}"
            rec=dict(n=len(g),with_colour=int(g.supported.sum()),independent_early_runs=g.run.nunique())
            finite=g.dropna(subset=["colour_var_e","colour_var_n"])
            rec["target_colour_covariance"]=dict(n=len(finite),median_variance_mas2yr2=(
                finite[["colour_var_e","colour_var_n"]].median().tolist() if len(finite) else None))
            for state,kind in [("0","M0"),("c","null"),("1","candidate")]:
                xy=g[["e"+state,"n"+state]].to_numpy()
                median=np.median(xy,axis=0);rad=np.linalg.norm(xy,axis=1)
                rec[kind]=dict(median=median,nmad=1.4826*np.median(abs(xy-median),axis=0),p68=np.quantile(rad,.68),
                    above20=int((rad>20).sum()),old_conditional_coverage=(abs(xy)<=g[["se","sn"]].to_numpy()).mean(axis=0))
                cells=g.groupby("core")[["e"+state,"n"+state]].median()
                support=g.groupby("core").size()
                mask=support>=30
                rec[kind]["spatial_zero"]=dict(minimum_per_origin=30,origins=int(mask.sum()),
                    objects=int(support[mask].sum()),axis_abs_median_p90=cells.loc[mask].abs().quantile(.9).tolist() if mask.any() else None)
            for method,pair,err in [("null",["ec","nc"],["null_se","null_sn"]),("candidate",["e1","n1"],["alt_se","alt_sn"])]:
                certified=g.dropna(subset=err)
                if method=="candidate":
                    certified=certified[certified.target_colour_complete]
                rec[method]["propagated_error_n"]=len(certified)
                if len(certified):
                    standardized=abs(certified[pair].to_numpy()/certified[err].to_numpy())
                    rec[method]["coverage_1sigma"]=(standardized<=1).mean(axis=0)
                    rec[method]["coverage_2sigma"]=(standardized<=2).mean(axis=0)
            rng=np.random.default_rng(261209)
            groups,unique=pd.factorize(g.run,sort=True)
            improvements=[]
            for _ in range(200):
                weights=np.bincount(rng.integers(len(unique),size=len(unique)),minlength=len(unique))[groups]
                idx=np.repeat(np.arange(len(g)),weights)
                improvements.append(abs(np.median(g[["ec","nc"]].to_numpy()[idx],axis=0))-abs(np.median(g[["e1","n1"]].to_numpy()[idx],axis=0)))
            rec["early_run_sensitivity_95_abs_zero_gain"]=np.quantile(improvements,[.025,.975],axis=0)
            summary[key]=rec
    bands=pd.concat([pd.read_parquet(folder/(e["core"]+".band.parquet")) for e in selected],ignore_index=True)
    bins=["bright","21-22","22-23"]
    bands["mag_bin"]=pd.cut(bands.mag,[0,21,22,23],labels=bins,right=False)
    bands["runs"]=np.where(bands.run_count==1,"one","multiple")
    bands["span_bin"]=pd.cut(bands.span,[0,10,15,20,np.inf],right=False)
    effects=[]
    for keys,g in bands.groupby(["sample","mag_bin","runs","span_bin","kind"],observed=True):
        xy=g[["e","n"]].to_numpy()
        effects.append(dict(sample=str(keys[0]),magnitude=str(keys[1]),sdss_runs=str(keys[2]),
            joint_years=str(keys[3]),instrument_band=str(keys[4]),sources=len(g),visits=int(g.visits.sum()),
            median=np.median(xy,axis=0),radial_p68=np.quantile(np.linalg.norm(xy,axis=1),.68)))
    save_json(work/"public/v26_color_pm_summary.json",dict(sample=summary,cores=len(selected),
        linear_band_effects=effects,band_definition="Only the colour-dependent displacement at frozen M0 weights. Group-offset changes are separate. Each band retains its actual source denominator.",
        scope="Frozen weights and original graph response, conditional point-prediction comparison. C0, group and coefficient draws are synchronized. Measured r-i/g-i source perturbations are common across epochs. Propagated coverage is ground-only and conditional on measured training colours; HLC/DR3 include external uncertainties and shared-reference effects. Adoption requires a complete robust refit."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sdss-sas",type=Path)
    args=p.parse_args()
    if args.sdss_sas is not None:
        if not (args.sdss_sas/"photoObj").is_dir():
            raise ValueError("Missing published SDSS fields")
        os.environ["DPM_SDSS_SAS"]=str(args.sdss_sas)
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
