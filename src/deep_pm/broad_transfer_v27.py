"""Check chromatic transfer in independently fixed morphology-neutral sources."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import os

import pandas as pd

from .color_trial_v26 import registration
from .continuous_reference import verify_directory
from .full_coordinate_catalogue import member_key
from .io import digest, save_json
from .mother_catalogue_v26 import open_mother
from .paired_reference_v27 import hashed, test_fold
from .reference_visits_v26 import read
from .robust_transfer_v27 import fit_sources
from .transfer_statistics_v27 import report


def registered(base, origins):
    stage=base/"v2.6"
    spectra=stage/"closure/all-owners/private_mode_qso.parquet"
    roles=stage/"identity/all-owners/calibration_roles.parquet"
    if digest(spectra)!=read(stage/"public/v26_ground_mode_validation_summary.json")["private_qso_sha256"]:
        raise ValueError("Changed frozen broad-catalogue spectral identities")
    if digest(roles)!=read(roles.with_suffix(".json"))["file_sha256"]:
        raise ValueError("Changed independent calibration roles")
    with open_mother(base) as db:
        db.execute("SET threads=12")
        db.execute("SET memory_limit='48GB'")
        db.register("origins",pd.DataFrame({"core":origins}))
        db.execute("""CREATE TEMP TABLE targets AS
            SELECT p.external AS member_key, p.reference_r AS mag FROM read_parquet(?) p
            ANTI JOIN (SELECT physical_id FROM read_parquet(?) WHERE has_training OR reference_count>1) r
            ON p.external=r.physical_id WHERE p.quality_mode<>'frozen_M0'
            AND p.reference_r>=21 AND p.reference_r<23""",[str(spectra),str(roles)])
        return db.sql("""SELECT * FROM (SELECT s.member_key,s.ids,s.groups,s.graph,s.mode,
                s.pm_e,s.pm_n,t.mag,regexp_extract(s.filename,'([^/]+)[.]parquet$',1) AS core
                FROM incremental_solutions s JOIN targets t USING(member_key)) src
                SEMI JOIN origins USING(core)""").fetchdf()


def one(task):
    base,entry,records,archive,version=task
    core=entry["core"]
    source=Path(entry["source"])
    folder=base/"v2.7/paired/morphology_neutral"
    path=folder/(core+".parquet")
    checkpoint=path.with_suffix(".json")
    rec=dict(version=version,source=entry["source_receipt_sha256"],rows=len(records))
    if checkpoint.is_file():
        ticket=read(checkpoint)
        if ticket["input"]!=rec or ticket["output"]!=digest(path):
            raise ValueError("Incompatible morphology-neutral transfer shard")
        return path
    if digest(verify_directory(source,("detections.csv",)))!=rec["source"]:
        raise ValueError("Changed source detection input")
    sources={}
    for slot,row in enumerate(records.itertuples(index=False)):
        if member_key(row.ids)!=row.member_key or len(row.groups)!=len(row.ids):
            raise ValueError("Changed physical membership or reference groups")
        sources[slot]=dict(detection_ids=list(row.ids),physical_groups=list(row.groups),
                           reference_model_sha256=row.graph,pm_icrs_masyr=[row.pm_e,row.pm_n])
    labels=records.assign(slot=range(len(records)),sample="QSO",e=0.,n=0.,external_e=0.,external_n=0.)
    frame=fit_sources(base,source,core,sources,labels,archive,True)
    tmp=path.with_suffix(".part")
    frame.to_parquet(tmp,index=False)
    tmp.replace(path)
    save_json(checkpoint,dict(input=rec,output=digest(path)))
    return path


def run(base,archive,workers):
    plan=base/"v2.4/joint/registration/private_full_coordinate_plan.json"
    entries=read(plan)["cores"]
    original={e["core"] for e in registration(entries)}
    extra=sorted((e for e in entries if e["core"] not in original and test_fold(e["core"])==0),
                 key=lambda e:hashed(e["core"]))[:128]
    entries={e["core"]:e for e in extra}
    targets=registered(base,list(entries))
    if not len(targets) or targets.member_key.duplicated().any():
        raise ValueError("Empty or duplicated frozen morphology-neutral sample")
    w=base/"v2.7"
    version={f:digest(w/"public"/("v27_"+f+"_geometry_summary.json")) for f in ("original","quality","strict")}
    source_file=w/"validation/morphology_neutral_qso.parquet"
    targets=targets.sort_values(["core","member_key"]).reset_index(drop=True)
    if not source_file.exists():
        tmp=source_file.with_suffix(".part")
        targets.to_parquet(tmp,index=False)
        tmp.replace(source_file)
    elif not targets.equals(pd.read_parquet(source_file)):
        # Arrow list columns need comparison by their signed serialized form.
        prior=pd.read_parquet(source_file,columns=["member_key","core","graph","mag"])
        if not prior.equals(targets[prior.columns]):
            raise ValueError("Frozen morphology-neutral sample changed")
    version.update(members=digest(source_file),implementation=digest(Path(__file__)),
                   refit=digest(Path(__file__).with_name("robust_transfer_v27.py")))
    folder=w/"paired/morphology_neutral"
    folder.mkdir(exist_ok=True)
    print("INDEPENDENT_INCREMENTAL_QSO",len(targets),targets["mode"].value_counts().to_dict(),flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        outputs=list(pool.map(one,[(base,entries[c],f,archive,version) for c,f in targets.groupby("core")],chunksize=1))
    frames=[]
    for path in outputs:
        frame=pd.read_parquet(path)
        if len(frame):
            frame["sample"]=frame["slot"].map(targets.loc[targets.core.eq(path.stem),"mode"].reset_index(drop=True))
            frames.append(frame)
    report(base,pd.concat(frames),len(targets),"v27_morphology_neutral_qso_transfer_summary.json")


if __name__=="__main__":
    import argparse
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use NERSC Slurm")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("--workers",type=int,default=12)
    a=p.parse_args()
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",a.archive,a.workers)
