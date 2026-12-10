"""Recover direct reference-galaxy membership by bounded physical-detection joins."""
from collections import Counter
import os
from pathlib import Path
import duckdb

from .alias_closure_v25 import literal
from .calibration_role_v26 import attach_reference_graph
from .identity_buckets_v26 import bucket_files,rows_to,segment,segments,shards
from .io import digest,save_json
from .reference_visits_v26 import read
from .wide_ownership_input_v26 import signature
from .wide_ownership_v26 import parquet


def stage_input(db,temp,base,kind):
    root=base/"v2.4/joint"
    if kind=="reference":
        attach_reference_graph(db,base)
        query="""SELECT c.detection_id AS id,c.reference,c.is_holdout,t.reference IS NOT NULL AS trained
                 FROM calibration.clean c LEFT JOIN fit_training t USING(reference)"""
    elif kind=="frozen":
        db.execute(f"ATTACH {literal(root/'catalogue/catalogue.duckdb')} AS m0 (READ_ONLY)")
        query="""SELECT c.detection_id AS id,s.member_sha256 AS physical_id FROM m0.claims c
                 JOIN m0.accepted s USING(src)"""
    else:
        path=base/"v2.6/identity/all-owners/claims/core=*/*.parquet"
        query=f"SELECT id,member_key AS physical_id FROM read_parquet({literal(path)})"
    shards(db,query,temp/"data","id")
    return {}


def by_detection(db,temp,k,root):
    ref=bucket_files(root,"reference",k)
    members=" UNION ALL ".join("SELECT id,physical_id FROM "+bucket_files(root,name,k) for name in ("frozen","extra"))
    query=f"""SELECT DISTINCT physical_id,reference,is_holdout,trained FROM ({members}) m JOIN {ref} c USING(id)"""
    shards(db,query,temp/"data","physical_id")
    return {}


def by_source(db,temp,k,root):
    inputs=bucket_files(root,"detection",k)
    grouped=f"""SELECT physical_id,count(*) AS reference_count,bool_or(trained) AS has_training,
             bool_or(is_holdout) AS has_holdout FROM (SELECT DISTINCT physical_id,reference,trained,is_holdout
             FROM {inputs}) s GROUP BY physical_id"""
    query=f"""SELECT *,CASE WHEN reference_count>1 THEN 'multiple_reference_identities'
          WHEN has_training AND has_holdout THEN 'conflicting_roles' WHEN has_training THEN 'C0_training_galaxy'
          WHEN has_holdout THEN 'held_galaxy' ELSE 'training_split_unused_in_solution' END AS calibration_role
          FROM ({grouped}) g"""
    path=temp/"part.parquet"
    rows_to(db,query,path)
    counts=dict(db.execute("SELECT calibration_role,count(*) FROM read_parquet(?) GROUP BY 1",[str(path)]).fetchall())
    return dict(counts=counts)


def run(base):
    work=base/"v2.6"
    out=work/"identity/all-owners"
    root=out/"bounded-reference"
    owner=read(work/"closure/all-owners/receipt.json")
    member=out/"claims/partition.json"
    if read(member)["catalogue"]!=owner["catalogue_sha256"]:
        raise ValueError("Changed physical membership")
    with duckdb.connect() as db:
        graph=attach_reference_graph(db,base)
    binding=dict(**graph,member_receipt=digest(member),ownership_sha256=owner["catalogue_sha256"])
    record=out/"calibration_roles.json"
    dest=out/"calibration_roles.parquet"
    if record.is_file():
        r=read(record)
        if any(r.get(k)!=v for k,v in binding.items()) or digest(dest)!=r["file_sha256"]:
            raise ValueError("Changed published calibration roles")
        return
    summaries=[]
    for name in ("reference","frozen","extra"):
        r=segment(root,name,"all",signature(binding),stage_input,(base,name),threads=3,memory=42)
        summaries.append(signature(r))
    key,_=segments(root,"detection",signature(summaries),by_detection,(root,),6)
    key,recs=segments(root,"source",key,by_source,(root,),6)
    counts=Counter()
    for r in recs:counts.update(r["counts"])
    if not counts["C0_training_galaxy"] or not counts["held_galaxy"]:
        raise ValueError("Actual fit and withheld identities not both represented")
    paths=sorted((root/"source").glob("*/part.parquet"))
    tmp=out/("calibration-role-"+os.environ["SLURM_JOB_ID"]+".parquet")
    with duckdb.connect() as db:
        rows_to(db,"SELECT * FROM "+parquet(paths),tmp)
        n=db.execute("SELECT count(*) FROM read_parquet(?)",[str(tmp)]).fetchone()[0]
    total=85860706+sum(r["closed"] for r in owner["modes"])
    if n!=sum(counts.values()) or n>total:
        raise ValueError("Reference counts exceed the signed parent")
    counts["no_reference_member_evidence"]=total-n
    tmp.replace(dest)
    result=dict(**binding,ground_sources=total,roles=dict(counts),file_sha256=digest(dest),parts=key,
                scope="Exact physical detections join the signed clean C0 graph and solved training indices. "
                "All rows sharing one physical source are grouped together across detection buckets. "
                "Sources without member evidence remain explicit in ground_with_role.")
    save_json(record,result)
    save_json(work/"public/v26_ground_calibration_roles_summary.json",result)


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):raise SystemExit("Use Slurm")
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--evaluate-spectra",action="store_true")
    args=parser.parse_args()
    base=Path(os.environ["PSCRATCH"])/"deep-proper-motion"
    run(base)
    if args.evaluate_spectra:
        from .qso_reference_roles_v26 import run as compare
        compare(base)
