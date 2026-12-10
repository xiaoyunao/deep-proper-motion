"""Generate checkpointed physical-source claims from the adopted reference."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
import faulthandler
from functools import lru_cache
from hashlib import sha256
from io import BufferedReader
from itertools import islice
import json
from multiprocessing import get_context
import os
from pathlib import Path
import resource
import sys
from time import monotonic

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.spatial import cKDTree

from .astrometry import project, unproject, years
from .boundary_increment_v26 import sky_owner
from .continuous_reference import verify_directory
from .coordinate_metric import fit_vector_motion, native_covariance, projected_covariance, reference_covariance
from .exposure_catalogues import coordinates, inside
from .full_coordinate_catalogue import member_key
from .held_sky_v26 import calibration
from .incremental_catalogue_v26 import registry
from .io import digest, save_json
from .production_archive_restore_v27 import restore_increment
from .reference_visits_v26 import optional_input, read
from .selection_ticket_v27 import signature
from .standard_motion import icrs_motion
from .stream_json import array_items
from .unified_selection_v27 import archive_stamp, native_quality, observing_night, photometric_visits, sdss_rows, source_photometry, target_mask
from .unified_trial_v27 import CheckedInput, raw_errors

SCHEMA=pa.schema([
    ("physical_id",pa.string()),("fit_member_sha",pa.string()),("origin",pa.string()),("owner",pa.string()),
    ("ids",pa.list_(pa.string())),("fit_ids",pa.list_(pa.string())),("groups",pa.list_(pa.string())),
    ("lineage",pa.list_(pa.string())),("native_flag_words",pa.list_(pa.string())),
    ("status",pa.string()),("mode",pa.string()),("source_flags",pa.list_(pa.string())),
    ("ra_deg",pa.float64()),("dec_deg",pa.float64()),("reference_epoch",pa.float64()),
    ("pm_e",pa.float64()),("pm_n",pa.float64()),("cov4",pa.list_(pa.float64())),
    ("sdss_var",pa.list_(pa.float32())),("nsc_var",pa.list_(pa.float32())),
    ("floor_var",pa.list_(pa.float32())),("shared_reference_var",pa.list_(pa.float32())),
    ("sdss_runs",pa.int32()),("nsc_nights",pa.int32()),("nsc_seasons",pa.int32()),("span_years",pa.float32()),
    ("nsc_span_years",pa.float32()),("bands",pa.list_(pa.string())),("instruments",pa.list_(pa.string())),
    ("maximum_group_leverage",pa.float32()),("dominant_group",pa.string()),("reduced_mahalanobis",pa.float32()),
    ("median_nsc_class_star",pa.float32()),("sdss_native_types",pa.list_(pa.int16())),
    ("has_neighbour_competition",pa.bool_()),("r",pa.float64()),("mag_status",pa.string()),
    ("phot_n",pa.int32()),("phot_only_r_count",pa.int32()),
    ("magnitude_source",pa.string()),("photometric_system",pa.string()),("magnitude_error_median",pa.float32()),
    ("reference_model_sha",pa.string()),("policy_sha",pa.string()),("adopted_model_sha",pa.string()),
    ("source_checkpoint_sha",pa.string()),("chromatic_support",pa.string()),
])
LEDGER=pa.schema([("origin",pa.string()),("reason",pa.string()),("ids",pa.list_(pa.string())),
                  ("related_source",pa.string())])
DETECTION_COLUMNS=("detection_id","survey","band","exposure_id","detector_id","instrument",
                   "time_scale","morphology","ra_deg","dec_deg","observation_time",
                   "sigma_east_mas","sigma_north_mas","magnitude","magnitude_error","quality_flags")


PREVIOUS_EXACT_METRIC="b4b8704bc65dde0e3ce6bf2c83b6039a0f1ac77289c3332c2b7afb0526f9aca5"
PREVIOUS_RAW_READER="4ee0b2f66656454aa5ad94064f7e83f45744c6b10d6c40e53917935332b18fbd"
# Explicit source/metric pairs with the same successful physical claims and values.
EQUIVALENT_SUCCESSFUL_KERNELS=(
    ("cf3872dcd77c109f9e23f046ec2df51a276b0ea0f54dd8d729befcde8392cdf4",PREVIOUS_EXACT_METRIC),
    ("dd21aee363ee1b0098db64d3121529095439cab3476f05342cf0a6586f091f87",PREVIOUS_EXACT_METRIC),
    ("d4668c5e0dc6e0bc11d739057099311efd1e51d767adf7abebc9b2347214b608",PREVIOUS_EXACT_METRIC),
    ("7865621719dea3409fe3b522c9d36a51607399e29a2087c7cc373ed19506591f",PREVIOUS_EXACT_METRIC),
    ("d014a378f57d24c783dd762a46bfc175586e0777aaf1f04a8f8c4c5af400904b",
     "5afe0f1cbfc6c9964ad5f91a9159aed2a1ff783a0525d7cf145fdd3c63ecce2c"),
)
PREVIOUS_STREAMED_KERNELS=("320ae961a9839204531c15f577b52e7a573e6b853770f245086315c21d17d706",
                           "b4faedea0f73c7cc44d407b878d541b255857eb670cfa8995bbe57faf14c345b",
                           "d0a96018efe884f9e34f402420f2e5253508f8beeff8fdfbf0377b4824b93dd7",
                           "c49a65ebe9c23be39563308d7afc01cc6c6484ec5dd419b61e00b3df612e6fb1",
                           "c922ceb7f0c4acd1d63914004d5f0b7c4cf2dc8e7a7eb35dcec698c70681b954")


@lru_cache(maxsize=1)
def context(base, small=False):
    work=base/"v2.7/main-production"
    manifest=work/("small_reference.json" if small else "adopted_reference.json")
    binding=read(manifest)
    policy=read(work/"dcr_decision.json")
    if binding["decision"]!=digest(work/"dcr_decision.json"):
        raise ValueError("The source worker requires a single adopted reference/model")
    if policy["adopted"]!="base":
        raise ValueError("Base source kernel cannot silently ignore adopted colour terms")
    membership={}
    models=[]
    for i,c in enumerate(binding["components"]):
        root=base/c["folder"]
        path=root/"private_c0_unfiltered.npz"
        if digest(root/"v22_reference_component_summary.json")!=c["solution"]:
            raise ValueError("Changed adopted reference summary")
        model=calibration(path)
        if model[-1]!=c["graph"] or membership.keys() & set(model[1]):
            raise ValueError("Invalid physical group scope")
        membership.update({k:(i,j) for j,k in enumerate(model[1])})
        models.append(model)
    return membership,models,digest(manifest),binding["decision"]


@lru_cache(maxsize=1)
def registry_digest(root):
    return digest(root/"registration/private_full_coordinate_plan.json")


@lru_cache(maxsize=1)
def challenge_inputs(base):
    folder=base/"v2.7/main-production/motion"
    receipt=folder/"receipt.json"
    if not receipt.is_file():
        return None, set(), None
    p=folder/"private_candidates.parquet"
    checksum=read(receipt)["output"]
    if digest(p)!=checksum:
        raise ValueError("Changed bounded-motion membership")
    return p,set(pd.read_parquet(p,columns=["owner"]).owner),checksum


def source_files(base,core):
    prior=base/"v2.4/joint/sources"/core/"private_standard_motion.json.gz"
    proof=prior.with_name("v22_source_core_summary.json")
    inc=base/"v2.6/incremental"/(core+".parquet")
    more=base/"v2.6/boundary"/(core+".parquet")
    ordinary=base/"v2.6/private_motion/ordinary"/(core+".members.parquet")
    sources=[(prior,read(proof)["private_output_sha256"][prior.name]),
             *[(p,read(p.with_suffix(".json"))["sha256"]) for p in [inc,more]]]
    challenge,owners,checksum=challenge_inputs(base)
    if core in owners:
        sources.insert(0,(challenge,checksum))
    if ordinary.exists():
        old=read(ordinary.with_name(core+".json"))
        if pq.ParquetFile(ordinary).metadata.num_rows!=old["tracks"]:
            raise ValueError("Ordinary-motion candidate ledger has a changed denominator")
        if old["tracks"]:
            sources.insert(0,(ordinary,digest(ordinary)))
    return sources



def historical_members(source_receipts,detindex,base,index,core):
    """Read earlier members as association hypotheses, with explicit competing claims."""
    for p,expected in source_receipts:
        if digest(p)!=expected:
            if p.parent!=base/"v2.6/incremental":
                raise ValueError(f"Changed archived source members in {p.parent.name}/{p.name}")
            p=restore_increment(base,p,expected,index)
        if p.name.endswith(".members.parquet") or p.name=="private_candidates.parquet":
            flt=[("owner","=",core)] if p.name=="private_candidates.parquet" else None
            for members in pd.read_parquet(p,columns=["ids"],filters=flt).ids:
                ix=detindex.get_indexer(members)
                if np.any(ix<0):
                    raise ValueError("A bounded proper-motion hypothesis lacks a ground detection")
                yield ix,"bounded_motion:"+member_key(members)
        elif p.suffix==".gz":
            for row in array_items(p):
                keys=row["detection_ids"]
                ix=detindex.get_indexer(keys)
                if np.any(ix<0):
                    raise ValueError("A legacy association references an absent visit")
                yield ix,member_key(keys)
        else:
            for batch in pq.ParquetFile(p).iter_batches(batch_size=16000,columns=["ids","member_key","status"]):
                data=batch.to_pandas()
                for row in data[data.status.isin(["finite_candidate","cross_owner_deferred"])].itertuples(index=False):
                    if row.ids is None:
                        continue
                    ix=detindex.get_indexer(row.ids)
                    if np.any(ix<0):
                        raise ValueError("An increment association references an absent visit")
                    yield ix,row.member_key


def tie_functions(base,index,d,visited,record):
    used=np.full(len(d),-1,dtype=np.int64)
    histories=[]
    members=[]
    competing=set()
    for ix,prior in historical_members(visited,d.index,base,index,registry(base/"v2.4/joint")[0][index]["core"]):
        existing=np.unique(used[ix])
        previous=existing[existing>=0]
        if len(previous):
            if len(previous)==1 and set(ix)<=set(members[previous[0]]):
                if prior not in histories[previous[0]]:
                    histories[previous[0]].append(prior)
            else:
                record("competing_previous_claim",ix,prior)
                competing.update(previous.tolist())
            continue
        used[ix]=len(members)
        members.append(ix.tolist())
        histories.append([prior])
    return used,members,histories,competing


def associate(base,index,d,visited,quality,ra,dec,obs,record):
    used,members,histories,competing=tie_functions(base,index,d,visited,record)
    # Search only usable sky coordinates. Unknown errors/times/reference
    # remain associated as photometry or explicit no-solution members.
    valid=np.flatnonzero(quality & np.isfinite(ra+dec) & (abs(dec)<=90))
    if not len(valid):
        return members,histories,set(),competing,set()
    uv=coordinates(ra[valid],dec[valid])
    tree=cKDTree(uv)
    old=used[valid]>=0
    radius=2*np.sin(np.deg2rad(1/3600)/2)
    tighter=radius*.65
    suspect=set()
    phot_conflict=set()
    is_r=d.band.eq("r").to_numpy()
    candidates=valid[~old]
    if old.any() and len(candidates):
        tree_old=cKDTree(uv[old])
        candidate_positions=uv[~old]
        a=valid[old]
        extra={}
        # Bound neighbor-list memory without capping or changing candidate order.
        for start in range(0,len(candidates),2048):
            stop=start+2048
            overlap=tree_old.query_ball_point(candidate_positions[start:stop],tighter)
            for ix,links in zip(candidates[start:stop],overlap):
                owners=np.unique(used[a[links]]) if len(links) else []
                if len(owners)==1:
                    slot=int(owners[0])
                    extra.setdefault(slot,[]).append(ix)
                elif len(owners)>1:
                    suspect.update(int(x) for x in owners)
                    if is_r[ix]:
                        phot_conflict.update(int(x) for x in owners)
                    record("ambiguous_supplement",np.concatenate(([ix],a[np.asarray(links,dtype=int)])))
        for slot,proposal in extra.items():
            visits=set(obs[members[slot]])
            by_exposure={}
            for ix in proposal:
                by_exposure.setdefault(obs[ix],[]).append(ix)
            for obsid,ix in by_exposure.items():
                if obsid not in visits and len(ix)==1:
                    members[slot].append(ix[0])
                    used[ix[0]]=slot
                elif len(ix)>1:
                    suspect.add(slot)
                    if np.any(is_r[ix]):
                        phot_conflict.add(slot)
                    record("multiple_supplements_same_exposure",np.asarray(ix))
    # Process the physical detection order rather than the CSV's row order.
    # Different simultaneous detections retain independent membership.
    indexes=np.flatnonzero(used[valid]<0)
    for j in indexes[np.argsort(d.detection_id.to_numpy()[valid[indexes]],kind="stable")]:
        seed=valid[j]
        if used[seed]>=0:
            continue
        neighborhood=np.asarray(tree.query_ball_point(uv[j],radius),int)
        available=valid[neighborhood[used[valid[neighborhood]]<0]]
        slot=len(members)
        others=set(obs[available])
        if len(others)!=len(available):
            # No tie is adjudicated by output row number. Retain the
            # competing members and leave this unresolved at closure.
            cluster=available.tolist()
            used[available]=slot
            suspect.add(slot)
            record("ambiguous_new_association",available)
            histories.append([])
            members.append(cluster)
            continue
        if len(neighborhood)>len(available):
            suspect.add(slot)
        used[available]=slot
        histories.append([])
        members.append(available.tolist())
    remaining=np.flatnonzero(used<0)
    if len(remaining):
        record("excluded_bad_or_unusable_position",remaining)
    return members,histories,suspect,competing,phot_conflict


def fit_row(ix,arrays,models):
    survey,component,gid,xy,time,cov,without_floor,julian_year,night,group=arrays
    early=survey[ix]=="SDSS"
    ref=int(component[ix[0]])
    model=fit_vector_motion(xy[ix],time[ix],cov[ix],2015.5)
    center,_,_,draw,_,graph=models[ref]
    common,_=reference_covariance(model.influence,draw[gid[ix]].transpose(1,0,2))
    state=icrs_motion(model.coeff[0],model.coeff[1],center,model.cov+common)
    jac=state["state_jacobian"][[1,3]]
    effect=np.einsum("ip,pnj->inj",jac,model.influence)
    # Decompose the conditional Fisher covariance using each IRLS visit's
    # effective variance; the floor is retained as a distinct contribution.
    single=np.einsum("ani,nij,anj->an",effect,without_floor[ix],effect)/model.weight
    floor=np.einsum("ani,nij,anj->an",effect,cov[ix]-without_floor[ix],effect)/model.weight
    shared=np.diag(jac@common@jac.T)
    variance=single[:,early].sum(axis=1)+single[:,~early].sum(axis=1)+floor.sum(axis=1)+shared
    covariance=state["covariance"]
    stabilized=False
    if not np.allclose(variance,np.diag(covariance)[[1,3]],rtol=1e-6,atol=1e-7) or np.linalg.eigvalsh(covariance).min()<=0:
        # Propagating the fitted influence avoids cancellation when extrapolating
        # minutes of data to J2015.5. Test rank in standardized state units.
        j=state["state_jacobian"]
        h=np.einsum("ip,pnj->inj",j,model.influence)
        total=np.einsum("pni,nij,qnj->pq",h,cov[ix]/model.weight[:,None,None],h)+j@common@j.T
        covariance=(total+total.T)*.5
        if not np.allclose(variance,np.diag(covariance)[[1,3]],rtol=1e-6,atol=1e-7):
            raise ValueError("The direct conditional ICRS variance does not close")
        diag=np.diag(covariance)
        if not np.isfinite(covariance).all() or (diag<=0).any():
            raise np.linalg.LinAlgError("The conditional ICRS state has unresolved rank")
        scale=np.sqrt(diag)
        np.linalg.cholesky(covariance/scale[:,None]/scale)
        stabilized=True
    leverage=np.linalg.norm(effect,axis=(0,2))
    group_names,index=np.unique(group[ix],return_inverse=True)
    contribution=np.bincount(index,weights=leverage)
    if early.any() and (~early).any():
        mode="joint_multi_epoch" if len(np.unique(time[ix]))>2 else "joint_two_epoch"
    else:
        mode="sdss_only" if early.any() else "nsc_only"
    return dict(ra_deg=float(state["position_deg"][0]),dec_deg=float(state["position_deg"][1]),reference_epoch=2015.5,
                pm_e=float(state["pm_icrs_masyr"][0]),pm_n=float(state["pm_icrs_masyr"][1]),
                cov4=covariance.ravel().tolist(),sdss_var=single[:,early].sum(axis=1).tolist(),
                nsc_var=single[:,~early].sum(axis=1).tolist(),floor_var=floor.sum(axis=1).tolist(),
                shared_reference_var=shared.tolist(), sdss_runs=len(set(night[ix][early])),
                nsc_nights=len(set(night[ix][~early])-{""}),nsc_seasons=len(set(julian_year[ix][~early])),
                span_years=float(model.span),dominant_group=str(group_names[contribution.argmax()]),maximum_group_leverage=float(contribution.max()/contribution.sum()),
                reduced_mahalanobis=model.chi2/(2*len(ix)-4) if len(ix)>2 else None,
                reference_model_sha=graph,mode=mode,status="finite",stabilized_covariance=stabilized)


def reference_binding(observed,components,models):
    return {g:models[components[g][0]][-1] if g in components else None for g in observed}


def same_successful_ticket(ticket,written):
    if ticket["sha256"]==written:
        return True
    content=ticket["content"]
    for kernel in PREVIOUS_STREAMED_KERNELS:
        streamed={**content,"implementation":{**content["implementation"],"production_targets_v27.py":kernel}}
        if sha256(json.dumps(streamed,sort_keys=True,separators=(",",":")).encode()).hexdigest()==written:
            return True
    for previous_kernel,previous_metric in EQUIVALENT_SUCCESSFUL_KERNELS:
        previous={**content,"implementation":{**content["implementation"],
                                               "production_targets_v27.py":previous_kernel,
                                               "coordinate_metric.py":previous_metric,
                                               "unified_trial_v27.py":PREVIOUS_RAW_READER}}
        if sha256(json.dumps(previous,sort_keys=True,separators=(",",":")).encode()).hexdigest()==written:
            return True
    return False


def physical_groups(frame,components):
    group=frame.exposure_id.astype(str).to_numpy(copy=True)
    early=frame.survey.eq("SDSS").to_numpy()
    if early.any():
        group[early]=(frame.loc[early,"exposure_id"].astype(str)+":"+
                      frame.loc[early,"detector_id"].astype(str)).to_numpy()
    code, names=pd.factorize(group,sort=True)
    lookup=np.asarray([components.get(name,(-1,-1)) for name in names],dtype=np.int32).reshape(-1,2)
    return group,names.tolist(),lookup[code,0],lookup[code,1]


def owner_cells(entries,axes):
    buckets={}
    for index,(w,e,s,n) in enumerate(axes):
        for ra in range(int(np.floor(w)),int(np.ceil(e))):
            for dec in range(int(np.floor(s)),int(np.ceil(n))):
                buckets.setdefault((ra%360,dec),[]).append(index)
    return {key:([entries[i] for i in pos],axes[pos]) for key,pos in buckets.items()}


@lru_cache(maxsize=1)
def owner_index(root):
    return owner_cells(*registry(root))


def indexed_owner(ra,dec,buckets):
    match=buckets.get((int(ra%360)%360,int(np.floor(dec))))
    return sky_owner(ra,dec,*match) if match else None


def process_io():
    path=Path("/proc/self/io")
    keys=("rchar","wchar","read_bytes","write_bytes")
    if not path.exists():
        return {}
    values=dict(line.split(":",1) for line in path.read_text().splitlines())
    return {k:int(values[k]) for k in keys}


def signed_detections(source,manifest):
    expected={name:value for versions in read(manifest)["stages"].values()
              for stage in versions[-1:] if stage["state"]=="completed"
              for name,value in stage["outputs"].items()}.get("detections.csv")
    if not expected:
        raise ValueError("Unsigned normalized detections")
    checked=CheckedInput(source/"detections.csv")
    with BufferedReader(checked,buffer_size=1024**2) as handle:
        frame=pd.read_csv(handle,usecols=DETECTION_COLUMNS,low_memory=False)
    if checked.hash.hexdigest()!=expected:
        raise ValueError("Changed normalized detections")
    if frame.empty:
        # CSV headers alone carry no numerical dtype, but a registered empty
        # observing shard still needs an ordinary zero-row signed receipt.
        frame=frame.astype({k:float for k in ("ra_deg","dec_deg","observation_time")})
    return frame


_DENSE_FITTER=None


def fit_track_block(bounds):
    return [_DENSE_FITTER(i) for i in range(*bounds)]


def fitted_tracks(fitter,n,workers):
    if workers==1:
        yield from map(fitter,range(n))
        return
    global _DENSE_FITTER
    _DENSE_FITTER=fitter
    spans=iter((i,min(i+1024,n)) for i in range(0,n,1024))
    try:
        # Inherit the read-only geometry and maintain ordered, bounded results.
        with ProcessPoolExecutor(max_workers=workers,mp_context=get_context("fork")) as pool:
            pending=[pool.submit(fit_track_block,span) for span in islice(spans,2*workers)]
            for span in spans:
                yield from pending.pop(0).result()
                pending.append(pool.submit(fit_track_block,span))
            for future in pending:
                yield from future.result()
    finally:
        _DENSE_FITTER=None


def one(task):
    base,index,archive=task[:3]
    small=len(task)>3 and task[3]
    dense_workers=task[4] if len(task)>4 else 1
    root=base/"v2.4/joint"
    entries,_=registry(root)
    entry=entries[index]
    name=entry["core"]
    source=Path(entry["source"])
    dest=base/"v2.7/main-production/origins"
    marker=dest/(name+".json")
    members=dest/(name+".parquet")
    ledger=dest/(name+".ledger.parquet")
    ts=monotonic()
    comp_index,models,graph_sha,model_sha=context(base,small)
    source_receipts=source_files(base,name)
    options=dict(dependencies=("production_targets_v27.py","unified_trial_v27.py","boundary_increment_v26.py"),
                 extra=dict(legacy_members=[sha for _,sha in source_receipts],
                            registry=registry_digest(root),
                            covariance="conditional IRLS plus synchronized draws; self inclusion flagged"))
    policy_sha=digest(Path(__file__).parents[2]/"configs/target_selection_v27.toml")
    source_manifest=verify_directory(source,())
    if digest(source_manifest)!=entry["source_receipt_sha256"]:
        raise ValueError("Changed normalized detections")
    if marker.exists():
        verify_directory(source,("detections.csv",))
        note=read(marker)
        inputs=note["native_sdss_inputs"]
        if any(archive_stamp(archive/name)!=stamp for name,stamp in inputs):
            raise ValueError("Changed the released SDSS astrometry or photometry input")
        options["extra"]["native_sdss_inputs"]=inputs
        reference=reference_binding(note["reference_groups"],comp_index,models)
        ticket=signature(entry["source_receipt_sha256"],reference,model_sha,**options)
        if not same_successful_ticket(ticket,note["ticket"]) or any(digest(p)!=note[p.name] for p in (members,ledger)):
            raise ValueError("Changed completed production origin")
        return note
    cpu=resource.getrusage(resource.RUSAGE_SELF)
    child_cpu=resource.getrusage(resource.RUSAGE_CHILDREN)
    io_start=process_io()
    d=signed_detections(source,source_manifest)
    restored=raw_errors(d,source)
    d=d.set_index("detection_id",drop=False,verify_integrity=True)
    previous=sdss_rows(d.detection_id[d.survey.eq("SDSS")],archive)
    inputs=previous.attrs.get("published_fields",[])
    options["extra"]["native_sdss_inputs"]=inputs
    frame=d.copy(deep=False)
    frame.index=pd.RangeIndex(len(frame))
    astro=target_mask(frame,previous)&frame.time_scale.eq("TT").to_numpy()
    good=native_quality(frame,previous)
    photo=photometric_visits(frame,previous)
    group,observed,component,gid=physical_groups(frame,comp_index)
    if small:
        main_groups=main_group_names(base)
        if main_groups.intersection(observed):
            return None
    reference=reference_binding(observed,comp_index,models)
    ticket=signature(entry["source_receipt_sha256"],reference,model_sha,**options)
    ra=frame.ra_deg.to_numpy(float).copy()
    dec=frame.dec_deg.to_numpy(float).copy()
    xy=np.full((len(d),2),np.nan)
    cov=np.full((len(d),2,2),np.nan)
    raw_cov=np.full_like(cov,np.nan)
    err=frame[["sigma_east_mas","sigma_north_mas"]].to_numpy(float)
    for i,(center,names,zero,_,__ ,graph) in enumerate(models):
        ix=np.flatnonzero((component==i)&astro)
        if len(ix):
            xy[ix]=project(ra[ix],dec[ix],center)-zero[gid[ix]]
            cov[ix]=projected_covariance(ra[ix],dec[ix],center,native_covariance(err[ix],50.))
            raw_cov[ix]=projected_covariance(ra[ix],dec[ix],center,native_covariance(err[ix],0.))
            ra[ix],dec[ix]=unproject(xy[ix],center).T
    obs=frame.exposure_id.astype(str).to_numpy()
    survey=frame.survey.to_numpy(str)
    ns=(survey=="NSC")
    time=np.full(len(d),np.nan)
    time[astro]=years(frame.observation_time.to_numpy()[astro])
    nights=np.full(len(d),"",dtype=object)
    nights[astro]=observing_night(frame.loc[astro]).fillna("").to_numpy()
    seasons=np.floor(time).copy()
    flags=frame.quality_flags.astype(str).to_numpy()
    if (~ns).any():
        native=previous.reindex(frame.detection_id[~ns])
        flags[~ns]=[f"{x:08x}:{y:08x}" for x,y in zip(native["flags"],native["flags2"])]
    xyz=coordinates(ra,dec)
    true_core=inside(ra,dec,entry["spec"])
    arrays=(survey,component,gid,xy,time,cov,raw_cov,seasons,nights,group)
    ids=d.detection_id.to_numpy()
    morphology=frame.morphology.to_numpy(float)
    band=frame.band.to_numpy(str)
    instrument=frame.instrument.to_numpy(str)
    counters=Counter()
    phot_unknown_finite=0
    temp=members.with_suffix(".part")
    ledger_temp=ledger.with_suffix(".part")
    with pq.ParquetWriter(ledger_temp,LEDGER,compression="zstd") as ledger_writer, \
            pq.ParquetWriter(temp,SCHEMA,compression="zstd") as writer:
        rows=[]

        def record(reason,ix,key=None):
            for start in range(0,len(ix),4096):
                rows.append(dict(origin=name,reason=reason,ids=ids[ix[start:start+4096]].tolist(),
                                 related_source=key))
                if len(rows)>=2048:
                    ledger_writer.write_table(pa.Table.from_pylist(rows,schema=LEDGER))
                    rows.clear()

        tracks,history,suspect,competing,phot_conflict=associate(
            base,index,d,source_receipts,good,ra,dec,obs,record)
        started=monotonic()

        def fit_track(track):
            ix=np.asarray(tracks[track],int)
            if not true_core[ix].any():
                return None,None
            if not good[ix].any():
                return None,("excluded_native_bad",ix,None)
            known=np.isfinite(ra[ix]+dec[ix])
            vi=ix[astro[ix]&(component[ix]>=0)]
            priors=history[track]
            # A shared historical track is stronger evidence than a static
            # isolated discovery; neither relaxes per-visit bad flags.
            unresolved=track in competing or (not priors and len(set(obs[ix]))<len(ix))
            all_ids=ids[ix].tolist()
            if unresolved:
                return None,("unresolved_identity",ix,None)
            kept=source_photometry(photo,ix,vi)
            if track in phot_conflict and kept["select_mag"] is None:
                kept["mag_status"]="ambiguous_r_identity"
            if kept["select_mag"] is not None and kept["select_mag"]>=23.5:
                return None,("r_at_least_23_5",ix,member_key(all_ids))
            unique=np.unique(component[vi])
            source_flags=[]
            if track in suspect: source_flags.append("crowded")
            if len(vi) and (err[vi]>200).any(): source_flags.append("large_native_uncertainty")
            if len(priors): source_flags.append("prior_membership")
            if any(p.startswith("bounded_motion:") for p in priors):
                source_flags.append("bounded_motion_candidate")
            if len(unique)>1:
                source_flags.append("multi_reference_component")
                status="reference_component_ambiguous"
            elif not len(vi):
                status="no_adopted_reference" if astro[ix].any() else "no_valid_astrometry"
            elif np.ptp(time[vi])<=0:
                status="insufficient_time_rank"
            else:
                status="finite"
            if status=="finite":
                try:
                    row=fit_row(vi,arrays,models)
                    if row.pop("stabilized_covariance"):
                        source_flags.append("stable_covariance_propagation")
                except np.linalg.LinAlgError:
                    status="numerical_time_rank"
            if status!="finite":
                if not known.any():
                    return None,(status,ix,None)
                v=xyz[ix][known].sum(axis=0)
                v/=np.linalg.norm(v)
                row=dict(ra_deg=float(np.rad2deg(np.arctan2(v[1],v[0]))%360),
                         dec_deg=float(np.rad2deg(np.arcsin(v[2]))),mode="position_only",status=status,
                         reference_epoch=float(np.median(time[vi])) if len(vi) else None,
                         sdss_runs=len(set(nights[vi][~ns[vi]])-{""}),
                         nsc_nights=len(set(nights[vi][ns[vi]])-{""}),nsc_seasons=len(set(seasons[vi][ns[vi]])),
                         span_years=float(np.ptp(time[vi])) if len(vi) else None)
            owner=name if inside(row["ra_deg"],row["dec_deg"],entry["spec"]) else indexed_owner(
                row["ra_deg"],row["dec_deg"],owner_index(root))
            identity=member_key(all_ids)
            evidence=("outside_footprint" if owner is None else "transfer_owner",ix,identity) if owner!=name else None
            late=morphology[ix][ns[ix]]
            late=late[np.isfinite(late)&(late>=0)&(late<=1)]
            types=morphology[ix][~ns[ix]]
            types=np.unique(types[np.isfinite(types)]).astype(int).tolist()
            late_visits=vi[ns[vi]]
            row.update(physical_id=identity,fit_member_sha=member_key(ids[vi]),
               origin=name,owner=owner,ids=all_ids,fit_ids=ids[vi].tolist(),groups=group[vi].tolist(),
               lineage=priors,native_flag_words=flags[ix].tolist(),source_flags=source_flags,
               has_neighbour_competition=track in suspect,
               bands=sorted(set(band[vi])),instruments=sorted(set(instrument[vi])),
               nsc_span_years=float(np.ptp(time[late_visits])) if len(late_visits) else None,
               median_nsc_class_star=float(np.median(late)) if len(late) else None,sdss_native_types=types,
               r=kept.pop("select_mag"),policy_sha=policy_sha,source_checkpoint_sha=ticket["sha256"],
               adopted_model_sha=model_sha,chromatic_support="base",**kept)
            return row,evidence

        buffer=[]
        for row,evidence in fitted_tracks(fit_track,len(tracks),dense_workers):
            if evidence is not None:
                record(*evidence)
            if row is None:
                if evidence is not None:
                    counters[evidence[0]]+=1
                continue
            status=row["status"]
            counters[status]+=1
            if row["mag_status"]!="available":
                counters[row["mag_status"]]+=1
                phot_unknown_finite+=int(status=="finite")
            buffer.append(row)
            if len(buffer)>=4096:
                writer.write_table(pa.Table.from_pylist(buffer,schema=SCHEMA))
                buffer.clear()
        if buffer:
            writer.write_table(pa.Table.from_pylist(buffer,schema=SCHEMA))
        if rows:
            ledger_writer.write_table(pa.Table.from_pylist(rows,schema=LEDGER))
    temp.replace(members)
    ledger_temp.replace(ledger)
    usage=resource.getrusage(resource.RUSAGE_SELF)
    child_usage=resource.getrusage(resource.RUSAGE_CHILDREN)
    io_end=process_io()
    note=dict(ticket=ticket["sha256"], origin=name,reference_groups=observed,reference=reference,model=model_sha,
              native_sdss_inputs=inputs,
              source_bytes=(source/"detections.csv").stat().st_size, detections=len(d),
              records=pq.ParquetFile(members).metadata.num_rows, counts=counters,
              unknown_r_finite=phot_unknown_finite, unresolved_group_visits=int((astro&(component<0)).sum()),
              restored_errors=restored, seconds=monotonic()-ts,fit_and_write_seconds=monotonic()-started,
              dense_fit_workers=dense_workers,
              cpu_seconds=(usage.ru_utime+usage.ru_stime-cpu.ru_utime-cpu.ru_stime+
                           child_usage.ru_utime+child_usage.ru_stime-child_cpu.ru_utime-child_cpu.ru_stime),
              peak_rss_mib=usage.ru_maxrss/1024,output_bytes=members.stat().st_size+ledger.stat().st_size,
              io={k:io_end[k]-v for k,v in io_start.items()},
              **{p.name:digest(p) for p in (members,ledger)})
    save_json(marker,note)
    return note


@lru_cache(maxsize=1)
def main_group_names(base):
    p=base/"v2.7/main-production/graph/private_group_components.parquet"
    return set(pd.read_parquet(p,columns=["group"])["group"])


def diagnostic_origin(task):
    faulthandler.dump_traceback_later(240,repeat=True)
    try:
        return one(task)
    finally:
        faulthandler.cancel_dump_traceback_later()


def benchmark_origins(entries):
    from .paired_reference_v27 import hashed
    from .production_cost_v27 import classify

    strata={}
    for i,e in enumerate(entries):
        if len(e["spec"]["ra"])!=2:
            raise ValueError("Unsupported origin geometry")
        size=(Path(e["source"])/"detections.csv").stat().st_size
        strata.setdefault(classify(e,size),[]).append(i)
    return {k:sorted(ix,key=lambda i:hashed("production-v27:"+entries[i]["core"]))[:8]
            for k,ix in strata.items()}


def run(base,archive,start,stop,workers,benchmark,small=False,disjoint_benchmark=False,
        dense_fit_workers=1,missing_under_gib=None):
    started=monotonic()
    entries,_=registry(base/"v2.4/joint")
    if small:
        import duckdb
        catalog=base/"v2.4/joint/catalogue/catalogue.duckdb"
        with duckdb.connect(str(catalog),read_only=True) as db:
            previous={r[0] for r in db.sql("SELECT core FROM accepted GROUP BY 1 HAVING min(component)>0").fetchall()}
        ids=[i for i,e in enumerate(entries) if e["core"] in previous]
        registered={"small":ids}
    elif benchmark:
        # Fixed sparse, middle-density, dense, and repeated S82 strata.
        registered=benchmark_origins(entries)
        ids=sorted(i for v in registered.values() for i in v)
    else:
        excluded={i for ix in benchmark_origins(entries).values() for i in ix} if disjoint_benchmark else set()
        ids=[i for i in range(start,stop) if i not in excluded]
        registered={"range":ids}
    folder=base/"v2.7/main-production/origins"
    folder.mkdir(exist_ok=True)
    reused={i for i in ids if (folder/(entries[i]["core"]+".json")).is_file()}
    if missing_under_gib is not None:
        sized=[((Path(entries[i]["source"])/"detections.csv").stat().st_size,i)
               for i in ids if i not in reused]
        ids=[i for size,i in sorted(sized) if size<=missing_under_gib*2**30]
        registered={"recovery_range":ids}
    # Fork shares the large immutable reference draws and group arrays.
    context(base,small)
    owner_index(base/"v2.4/joint")
    if small:
        main_group_names(base)
    receipts={}
    failures=[]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        work=diagnostic_origin if benchmark else one
        futures={pool.submit(work,(base,i,archive,small,dense_fit_workers)):i for i in ids}
        for future in as_completed(futures):
            index=futures[future]
            try:
                result=future.result()
            except Exception as exc:
                failures.append(entries[index]["core"])
                print(f"Origin {failures[-1]} failed: {exc!r}",file=sys.stderr,flush=True)
            else:
                if result is not None:
                    receipts[index]=result
    fresh=[r for i,r in receipts.items() if i not in reused]
    receipts=[receipts[i] for i in sorted(receipts)]
    stage=base/"v2.7/public"
    name="v27_production_small_origins_summary.json" if small else "v27_production_first_partitions_summary.json" if benchmark else f"v27_production_origins_{start}_{stop}_summary.json"
    if missing_under_gib is not None:
        name=f"v27_production_origins_recovery_{os.environ['SLURM_JOB_ID']}_summary.json"
    save_json(stage/name,dict(origins=len(receipts),records=sum(r["records"] for r in receipts),
        detections=sum(r["detections"] for r in receipts), input_bytes=sum(r["source_bytes"] for r in receipts),
        cpu_seconds=sum(r["cpu_seconds"] for r in receipts), wall_seconds=monotonic()-started,
        workers=workers,parent_allocation=os.environ["SLURM_JOB_ID"],fresh_origins=len(fresh),failed_origins=len(failures),
        fresh_cpu_seconds=sum(r["cpu_seconds"] for r in fresh),fresh_input_bytes=sum(r["source_bytes"] for r in fresh),
        high_rss_mib=max([r["peak_rss_mib"] for r in receipts]+[0.]), output_bytes=sum(r["output_bytes"] for r in receipts),
        io=dict(sum((Counter(r["io"]) for r in receipts),Counter())),
        counts=sum((Counter(r["counts"]) for r in receipts),Counter()),
        strata={k:len(v) for k,v in registered.items()},receipts=[digest(folder/(r["origin"]+".json")) for r in receipts],
        scope="Persistent production origin claims. Final identity, footprint and public science use the closed owner table."))
    if failures:
        raise RuntimeError(f"{len(failures)} origins failed; successful origin receipts remain available")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("--start",type=int,default=0)
    p.add_argument("--stop",type=int,default=18110)
    p.add_argument("--workers",type=int,default=16)
    p.add_argument("--dense-fit-workers",type=int,default=1,
                   help="Parallelize ordered track fitting inside one exceptional origin")
    p.add_argument("--disjoint-benchmark",action="store_true",
                   help="Skip the fixed retained benchmark origins during a concurrent production wave")
    mode=p.add_mutually_exclusive_group()
    mode.add_argument("--benchmark",action="store_true")
    mode.add_argument("--small",action="store_true")
    mode.add_argument("--missing-under-gib",type=float,
                      help="Process uncheckpointed origins by size up to this input size in GiB")
    a=p.parse_args()
    if not os.getenv("SLURM_JOB_ID"):
        p.error("Use NERSC Slurm")
    if not 0<=a.start<a.stop<=18110 or not 1<=a.workers<=int(os.environ["SLURM_CPUS_PER_TASK"]):
        p.error("Invalid source range or worker count for this allocation")
    if a.missing_under_gib is not None and not 0<a.missing_under_gib<100:
        p.error("Invalid recovery input size limit")
    if a.dense_fit_workers!=1 and (a.benchmark or a.small or a.workers!=1 or a.stop-a.start!=1
            or not 2<=a.dense_fit_workers<int(os.environ["SLURM_CPUS_PER_TASK"])):
        p.error("Dense fitting requires a single origin and sufficient allocated CPUs")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",a.archive,a.start,a.stop,a.workers,
        a.benchmark,a.small,a.disjoint_benchmark,a.dense_fit_workers,a.missing_under_gib)
