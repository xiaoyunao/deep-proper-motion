"""One prospective SDSS-inclusive DCR comparison on fresh physical sources."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from functools import lru_cache
from multiprocessing import Pool, TimeoutError
from time import monotonic
import argparse
import os

import numpy as np
import pandas as pd
from pyarrow import types
from pyarrow.parquet import ParquetFile

from .adoption_v27 import paired_geometry
from .color_trial_v26 import core_model, registration
from .continuous_reference import verify_directory
from .held_sky_v26 import calibration
from .io import digest, save_json
from .mother_catalogue_v26 import open_mother
from .paired_reference_v27 import hashed, test_fold
from .reference_visits_v26 import read
from .robust_transfer_v27 import fit_sources
from .stream_json import array_items
from .transfer_statistics_v27 import metrics, safe

BANDS={"APO/r","DECam/g","DECam/r"}
VERSION="v27-final-dcr-5637434"
FROZEN_PARENT_IMPLEMENTATION="9a444b398d6ab84f3c533b709023979010bc2dc479f571b82ed75565b84e6d7e"


def original_scope(entries):
    old={e["core"] for e in registration(entries)}
    last=sorted((e["core"] for e in entries if e["core"] not in old and test_fold(e["core"])==0),key=hashed)[:128]
    return old|set(last)


def validation_sources(base, entries, previous, folder):
    """Freeze one physical-source parent before evaluating either fit."""
    w=base/"v2.6"
    root=base/"v2.4/joint"
    q=w/"closure/all-owners/private_mode_qso.parquet"
    h=w/"closure/all-owners/private_hlc_increment.parquet"
    hz=root/"assessment/s82/private_pairs.parquet"
    gps=w/"private_gps1_verified/matches.parquet"
    role=w/"identity/all-owners/calibration_roles.parquet"
    bindings={
        q:read(w/"public/v26_ground_mode_validation_summary.json")["private_qso_sha256"],
        h:read(w/"public/v26_stripe82_all_owners_summary.json")["private_pairs"],
        hz:read(hz.with_name("v24_stripe82_comparison_summary.json"))["pair_sha256"],
        role:read(role.with_suffix(".json"))["file_sha256"],
        gps:digest(gps),
    }
    if any(digest(p)!=sha for p,sha in bindings.items()):
        raise ValueError("Changed external evaluation evidence")
    f=folder/"private_fresh_parent.parquet"
    receipt=f.with_suffix(".json")
    rules=dict(version=VERSION,implementation=FROZEN_PARENT_IMPLEMENTATION,
               input={str(p.relative_to(base)):s for p,s in bindings.items()},
               previous_origin_count=len(previous),policy="joint multi-epoch; fixed ground physical membership, source observed r, pre-outcome per-core rank")
    if receipt.exists():
        if read(receipt)["rules"]!=rules or read(receipt)["sha"]!=digest(f):
            raise ValueError("Changed preregistered validation input")
        return pd.read_parquet(f)
    # A reproducible cross-sky allocation with dedicated stellar footprints.
    fresh=[e for e in entries if e["core"] not in previous]
    strata={}
    for e in fresh:
        ra=np.mean(e["spec"]["ra"])%360
        dec=np.mean(e["spec"]["dec"])
        sky="S82" if abs(dec)<1.15 and (ra<50 or ra>310) else "south" if dec<13 else "north"
        strata.setdefault(sky,[]).append(e["core"])
    q_cores=set()
    for sky,cores in strata.items():
        q_cores.update(sorted(cores,key=lambda c:hashed(VERSION+c))[:{"S82":86,"south":230,"north":210}[sky]])
    registry=pd.DataFrame(dict(core=[e["core"] for e in fresh]))
    registry["sample_qso"]=registry.core.isin(q_cores)
    with open_mother(base) as db:
        db.execute("SET threads=16")
        db.execute("SET memory_limit='42GB'")
        db.execute("SET temp_directory=?",[os.environ["TMPDIR"]])
        db.register("fresh",registry)
        db.execute("""CREATE TEMP TABLE labels AS
           SELECT p.external AS physical_id, p.reference_r AS external_r, 'QSO' AS sample,
                  0.0 AS e,0.0 AS n,0.0 AS external_e,0.0 AS external_n FROM read_parquet(?) p
           WHERE p.reference_r>=20.5 AND p.reference_r<24
           UNION ALL
           SELECT h.ground_member,h.r,'HLC',h.pm_e,h.pm_n,z.se_e,z.se_n FROM read_parquet(?) h
           JOIN read_parquet(?) z USING(identity)
           WHERE h.ground_member IS NOT NULL AND h.r>=20.5 AND h.r<24
           UNION ALL
           SELECT a.member_sha256,g.rmag,'GPS1+',g.pmxRA,g.pmxDE,g.e_pmxRA,g.e_pmxDE
           FROM read_parquet(?) g JOIN m0.accepted a USING(src) WHERE g.rmag>=20.5 AND g.rmag<24
        """,[str(q),str(h),str(hz),str(gps)])
        db.execute("""CREATE TEMP TABLE eligible AS SELECT DISTINCT l.* FROM labels l
          ANTI JOIN (SELECT physical_id FROM read_parquet(?) WHERE has_training OR reference_count>1) r USING(physical_id)
          WHERE isfinite(e+n)""",[str(role)])
        records=db.sql("""WITH old AS (
             SELECT a.core, a.slot, a.member_sha256 AS physical_id, a.reference_model_sha256 AS graph,
                    a.pm_e, a.pm_n, p.* EXCLUDE(physical_id)
             FROM m0.accepted a JOIN eligible p ON a.member_sha256=p.physical_id
             JOIN fresh f USING(core) WHERE a.n_members>2 AND (p.sample<>'QSO' OR f.sample_qso)),
          added AS (
             SELECT o.core, NULL::BIGINT AS slot, o.member_key AS physical_id, o.graph, o.pm_e, o.pm_n,
                    p.* EXCLUDE(physical_id)
             FROM (SELECT regexp_extract(s.filename,'([^/]+)[.]parquet$',1) AS core,
                          s.member_key,s.graph,s.pm_e,s.pm_n FROM incremental_solutions s
                    WHERE s.mode='joint_multi_epoch') o
             JOIN fresh f USING(core) JOIN eligible p ON o.member_key=p.physical_id
                    AND (p.sample<>'QSO' OR f.sample_qso)
          ), combined AS (SELECT * FROM old UNION ALL SELECT * FROM added)
          SELECT * FROM combined QUALIFY row_number() OVER (
              PARTITION BY core,sample,floor(external_r) ORDER BY md5(physical_id||'v27-final-dcr-5637434'))
              <= CASE WHEN sample='QSO' THEN 140 ELSE 130 END""").fetchdf()
    if records.duplicated(["physical_id","sample"]).any():
        raise ValueError("Ambiguous external validation parent")
    records=records.sort_values(["core","sample","physical_id"]).reset_index(drop=True)
    tmp=f.with_suffix(".part")
    records.to_parquet(tmp,index=False,compression="zstd")
    tmp.replace(f)
    save_json(receipt,dict(rules=rules,sha=digest(f),records=len(records),
                          scopes=records.groupby("sample").core.nunique().to_dict()))
    return records


def fit_reference(base, fresh, folder, archive, workers):
    w=base/"v2.7"
    old=w/"paired/visits.parquet"
    if digest(old)!=read(w/"public/v27_reference_trial_intake_summary.json")["visit_sha"]:
        raise ValueError("Changed native reference training cache")
    fields=pd.read_parquet(old)
    # Keep complete reference identities in a fixed hash-thinned training set.
    train=fields.loc[~fields.is_holdout & ~fields.external_origin].copy()
    rid=pd.util.hash_pandas_object(train.reference,index=False).to_numpy()
    train=train.loc[rid%2==0]
    old_parts=[pd.read_parquet(p) for p in (w/"paired/quality").glob("leave-group-*.parquet")]
    prior_conditions=set(x for d in old_parts if "condition" in d for x in d.condition)
    chosen=sorted(fresh,key=lambda c:hashed(VERSION+"-sky-"+c))[:192]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        known=set(fields.reference)
        frames=list(pool.map(read_fresh_reference,[(base,c,known) for c in chosen],chunksize=8))
    held=pd.concat(frames,ignore_index=True)
    frame=pd.concat([train,held],ignore_index=True)
    frame=frame.loc[frame.component.eq(0)].reset_index(drop=True)
    result=core_model(base,0,frame,archive,output=folder,strict="native",eligible_kinds=BANDS,
        independent_filter=lambda v:~v.condition.isin(prior_conditions))
    save_json(folder/"reference.json",dict(result=result,fresh_origins=len(chosen),fresh_held_visits=len(held),
                                           old_condition_count=len(prior_conditions)))
    return result


def read_fresh_reference(task):
    base, name, previous=task
    path=base/"v2.6/visits"/(name+".parquet")
    mark=read(path.with_suffix(".json"))
    if not mark["rows"]:
        return pd.DataFrame()
    if digest(path)!=mark["sha256"]:
        raise ValueError("Changed held reference archive")
    g=pd.read_parquet(path)
    selector=pd.util.hash_pandas_object(g.reference,index=False).to_numpy()%16==0
    g=g.loc[g.is_holdout & selector & ~g.reference.isin(previous)].copy()
    flag=base/"v2.7/reference-flags"/(name+".json")
    data=read(flag)
    if data["rejected"]:
        measured=flag.with_suffix(".parquet")
        if digest(measured)!=data["amendment"]:
            raise ValueError("Changed reference bad flags")
        g=g.loc[~g.detection_id.isin(pd.read_parquet(measured,columns=["detection_id"]).detection_id)].copy()
    g["external_origin"]=True
    g["native_good"]=True
    return g


def registered_members(base,core,rows):
    """Resolve the signed validation identities in historical slot order."""
    science=base/"v2.4/joint/sources"/core/"private_standard_motion.json.gz"
    old=rows.slot.notna()
    wanted=set(rows.slot[old])
    records={}
    if wanted:
        proof=read(science.with_name("v22_source_core_summary.json"))
        if digest(science)!=proof["private_output_sha256"][science.name]:
            raise ValueError("Changed previous source membership")
        records={i:x for i,x in enumerate(array_items(science)) if i in wanted}
    labels=rows.copy()
    labels["slot"]=labels.slot.fillna(-1).astype(int)
    wanted=set(rows.physical_id[~old])
    if wanted:
        for part in ("incremental","boundary"):
            if not wanted:
                break
            capsule=base/"v2.6"/part/(core+".parquet")
            if digest(capsule)!=read(capsule.with_suffix(".json"))["sha256"]:
                raise ValueError("Changed increment source capsule")
            file=ParquetFile(capsule)
            if not file.metadata.num_rows or types.is_null(file.schema_arrow.field("member_key").type):
                continue
            table=pd.read_parquet(capsule,filters=[("member_key","in",list(wanted))],
                                  columns=["member_key","ids","groups","graph","pm_e","pm_n"])
            for r in table.itertuples(index=False):
                if r.member_key not in wanted:
                    continue
                slot=-len(records)-2
                labels.loc[labels.physical_id.eq(r.member_key),"slot"]=slot
                records[slot]=dict(detection_ids=list(r.ids),physical_groups=list(r.groups),
                                   reference_model_sha256=r.graph,pm_icrs_masyr=[r.pm_e,r.pm_n])
                wanted.remove(r.member_key)
        if wanted:
            raise ValueError("A registered physical target is missing from its signed source")
    labels["mag"]=labels.external_r
    from .full_coordinate_catalogue import member_key
    for r in labels.itertuples(index=False):
        if member_key(records[r.slot]["detection_ids"])!=r.physical_id:
            raise ValueError("Wrong physical validation identity")
    return records,labels


def one(task):
    base,entry,rows,archive,folder=task
    core=entry["core"]
    path=folder/"fits"/(core+".parquet")
    marker=path.with_suffix(".json")
    if marker.exists():
        previous=read(marker)
        if previous["rows"] and digest(path)!=previous["sha256"]:
            raise ValueError("Changed completed DCR fit shard")
        return path if previous["rows"] else None
    if path.exists() and ParquetFile(path).metadata.num_rows>0:
        # The original worker wrote these complete Parquet files after fitting
        # the same frozen parent and reference model. An incomplete write has
        # no usable footer and failed before it could become an atomic result.
        saved=pd.read_parquet(path,columns=["core","sample","model"])
        if set(saved.core)!={core} or not set(saved["sample"])<=set(rows["sample"]):
            raise ValueError("Existing DCR result belongs to a different parent")
        save_json(marker,dict(rows=len(saved),sha256=digest(path)))
        return path
    source=Path(entry["source"])
    if digest(verify_directory(source,("detections.csv",)))!=entry["source_receipt_sha256"]:
        raise ValueError("Changed normalized target input")
    records,labels=registered_members(base,core,rows)
    fits=fit_sources(base,source,core,records,labels,archive,True,
                     models=trial_models(base,folder),unified=True)
    if not len(fits):
        save_json(marker,dict(rows=0,sha256=None))
        return None
    temp=path.with_suffix(".part")
    fits.to_parquet(temp,index=False)
    temp.replace(path)
    save_json(marker,dict(rows=len(fits),sha256=digest(path)))
    return path


@lru_cache(maxsize=1)
def trial_models(base,folder):
    root=base/"v2.4/joint/reference/component-0000/private_c0_unfiltered.npz"
    center,names,b,draw,_,graph=calibration(root)
    path=folder/"component-0.npz"
    if digest(path)!=read(folder/"reference.json")["result"]["solution"]:
        raise ValueError("Unexpected trial reference binding")
    with np.load(path,allow_pickle=False) as a:
        return {graph:dict(center=center,names=names,b=b,draw=draw,models={"native":{k:a[k] for k in a.files}})}


def motion_endpoints(data):
    controls=data[data.model.eq("native/base")]
    alternatives=data[data.model.eq("native/DCR")]
    joint=alternatives.merge(controls,on=["core","slot","sample"],suffixes=("","_0"),validate="one_to_one")
    joint=joint[joint.is_joint_multi]
    complete={}
    supported=joint.chromatic_visits.gt(0)
    for label,sel in [("parent",np.ones(len(joint),bool)),("supported",supported)]:
        sample=joint.loc[sel]
        tables=[]
        for (catalog,mag),f in sample.groupby(["sample",np.floor(sample.mag)]):
            tables.append(dict(sample=catalog,r=int(mag),n=len(f),groups=f.run.nunique(),
                base=safe(metrics(f[["east_0","north_0"]].to_numpy())),
                dcr=safe(metrics(f[["east","north"]].to_numpy())),
                external_se=safe(f[["external_e","external_n"]].median().to_numpy())))
        complete[label]=tables
    q=joint.loc[supported & joint["sample"].eq("QSO") & joint.run.map(test_fold).eq(0)].reset_index(drop=True)
    ix=[np.flatnonzero(np.floor(q.mag)==m) for m in [21,22]]
    if min(map(len,ix))==0:
        return complete,dict(status="missing_faint_bin"),False
    before=q[["east_0","north_0"]].to_numpy()
    after=q[["east","north"]].to_numpy()
    runs=list(q.groupby("run").indices.values())
    def comparison(x):
        return np.r_[np.abs(x[1][:2])-np.abs(x[0][:2]),x[1][2:5]/x[0][2:5]-1,x[1][5]-x[0][5]]
    def pairs(seq):
        return np.asarray([comparison((metrics(before[z]),metrics(after[z]))) for z in seq])
    delta=pairs(ix)
    rng=np.random.default_rng(5637434)
    simulations=[]
    for _ in range(800):
        rows=np.concatenate([runs[k] for k in rng.integers(len(runs),size=len(runs))])
        sub=[rows[np.floor(q.mag.to_numpy()[rows])==m] for m in (21,22)]
        if min(map(len,sub)):
            simulations.append(pairs(sub))
    draws=np.asarray(simulations)
    upper=np.quantile(draws,.975,axis=0)
    endpoint=delta[:,1].mean()
    bound=float(np.quantile(draws[:,:,1].mean(axis=1),.975))
    available=len(runs)>=2 and len(draws)>=760
    accepted=available and endpoint<=-.1 and bound<0 and (upper<=np.array([.1,.1,.05,.05,.05,.002])).all()
    return complete,dict(n=list(map(len,ix)),physical_run_blocks=len(runs),change=delta,paired_upper=upper,
                         delta=endpoint,delta_high95=bound,replicates=len(draws),
                         order=["abs_e","abs_n","relative_nmad_e","relative_nmad_n","relative_p68","absolute_tail"]),bool(accepted)


def run(base,archive,workers,seconds=None):
    start=monotonic()
    entries=read(base/"v2.4/joint/registration/private_full_coordinate_plan.json")["cores"]
    old=original_scope(entries)
    fresh={e["core"]:e for e in entries if e["core"] not in old}
    folder=base/"v2.7/main-production/dcr"
    (folder/"fits").mkdir(parents=True,exist_ok=True)
    sources=validation_sources(base,entries,old,folder)
    print("FRESH_PARENT",len(sources),sources.groupby("sample").size().to_dict(),flush=True)
    proof=folder/"reference.json"
    ref=read(proof)["result"] if proof.exists() else fit_reference(base,fresh,folder,archive,workers)
    print("REFERENCE_CANDIDATE",ref.get("status"),flush=True)
    geometry=paired_geometry(folder)
    evidence=dict(reference=ref,held_geometry=geometry,frozen_parent=len(sources))
    decision="base"
    if ref.get("status")=="fit" and len(sources):
        trial_models(base,folder)
        tasks=[(base,fresh[c],g,archive,folder) for c,g in sources.groupby("core")]
        if seconds is None:
            with ProcessPoolExecutor(max_workers=workers) as p:
                output=list(p.map(one,tasks,chunksize=1))
        else:
            output=[]
            with Pool(processes=workers) as p:
                pending=p.imap_unordered(one,tasks,chunksize=1)
                while len(output)<len(tasks):
                    try:
                        output.append(pending.next(timeout=max(.001,seconds-(monotonic()-start))))
                    except TimeoutError:
                        print("DCR_FITS_AT_DEADLINE",len(output),len(tasks),flush=True)
                        incomplete_readout(base)
                        return
        validated=[pd.read_parquet(p) for p in output if p is not None]
        if validated:
            all_pop,endpoint,passes=motion_endpoints(pd.concat(validated,ignore_index=True))
            independent_geometry=all(k in geometry and geometry[k]["interval"] is not None
                                     and geometry[k]["interval"][0]<=0 for k in BANDS)
            if passes and independent_geometry and set(ref["conditions"])==BANDS:
                decision="physical_dcr"
            evidence.update(populations=all_pop,endpoints=endpoint,passes_pm=passes,passes_geometry=independent_geometry)
    save_json(base/"v2.7/public/v27_final_dcr_summary.json",dict(evidence,decision=decision,previous_decision="preserved",
                elapsed_seconds=monotonic()-start,scope="Fresh, previously uninspected origins with held groups and physical references. Fixed APO r and DECam g/r. Paired robust PM, resampling dominant physical SDSS runs."))


def incomplete_readout(base):
    """Record valid partial work if the fixed DCR attempt reaches its cap."""
    w=base/"v2.7"
    folder=w/"main-production/dcr"
    registered=folder/"private_fresh_parent.json"
    fit_receipts=[]
    partial=[]
    for path in sorted((folder/"fits").glob("*.parquet")):
        try:
            meta=ParquetFile(path).metadata
            if meta.num_rows:
                partial.append(pd.read_parquet(path))
                fit_receipts.append(digest(path))
        except (OSError,ValueError):
            continue
    if partial:
        table=pd.concat(partial,ignore_index=True)
        _, endpoints, _=motion_endpoints(table)
        n=len(table)
    else:
        endpoints=None
        n=0
    proof=folder/"reference.json"
    report=w/"public/v27_final_dcr_summary.json"
    if report.exists():
        raise ValueError("A complete DCR outcome already exists")
    save_json(report,dict(decision="base", previous_decision="preserved", status="inconclusive",
                registered=read(registered)["records"] if registered.exists() else 0,
                candidate_results=n, partial_endpoints=endpoints,
        reference=read(proof) if proof.exists() else None,
        held_geometry=paired_geometry(folder) if proof.exists() else None,shards=fit_receipts,
                scope="Budget-bounded evaluation did not complete the registered comparison. "
                      "Any available results are conditional descriptions and never select the model."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path)
    parser.add_argument("--workers",type=int,default=32)
    parser.add_argument("--seconds",type=float,help="Stop refits early enough to preserve their capped readout")
    parser.add_argument("--partial",action="store_true")
    args=parser.parse_args()
    base=Path(os.environ["PSCRATCH"])/"deep-proper-motion"
    if args.partial:
        incomplete_readout(base)
    else:
        run(base,args.archive,args.workers,args.seconds)
