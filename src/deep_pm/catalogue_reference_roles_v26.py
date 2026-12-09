"""Publish sparse member evidence for the C0 reference role of each finite ground source."""
import os
from pathlib import Path

import duckdb

from .alias_closure_v25 import literal
from .calibration_role_v26 import attach_reference_graph
from .io import digest, save_json
from .reference_visits_v26 import read


def attach_published_roles(db, base):
    directory=Path(base)/"v2.6/identity/all-owners"
    path=directory/"calibration_roles.parquet"
    receipt=read(directory/"calibration_roles.json")
    source=(directory/"claims/partition.json" if "member_receipt" in receipt else directory/"receipt.json")
    expected=receipt.get("member_receipt",receipt.get("identity_receipt"))
    if receipt["file_sha256"]!=digest(path) or expected!=digest(source):
        raise ValueError("Changed calibration-role publication")
    db.execute(f"""CREATE TEMP VIEW ground_with_role AS SELECT g.*,coalesce(r.calibration_role,
        'no_reference_member_evidence') AS calibration_role,coalesce(r.reference_count,0) AS reference_count,
        coalesce(r.has_training,false) AS has_training,coalesce(r.has_holdout,false) AS has_holdout
        FROM ground g LEFT JOIN read_parquet({literal(path)}) r ON g.physical_id=r.physical_id""")


def run(base):
    root=base/"v2.4/joint"
    work=base/"v2.6"
    out=work/"identity/all-owners"
    owner=read(work/"closure/all-owners/receipt.json")
    claims=out/"claims/partition.json"
    source=digest(claims)
    if read(claims)["catalogue"]!=owner["catalogue_sha256"]:
        raise ValueError("Closed ground members differ from the ownership receipt")
    dest=out/"calibration_roles.parquet"
    public=work/"public/v26_ground_calibration_roles_summary.json"
    with duckdb.connect() as db:
        db.execute("SET threads=12")
        db.execute("SET memory_limit='84GB'")
        db.execute("SET temp_directory=?", [os.environ["TMPDIR"]])
        binding=attach_reference_graph(db,base)
        ticket=dict(**binding,member_receipt=source,ownership_sha256=owner["catalogue_sha256"])
        receipt=out/"calibration_roles.json"
        if receipt.is_file():
            result=read(receipt)
            if any(result[k]!=v for k,v in ticket.items()) or digest(dest)!=result["file_sha256"]:
                raise ValueError("Changed signed calibration role catalogue")
            save_json(public,result)
            return
        db.execute(f"ATTACH {literal(root/'catalogue/catalogue.duckdb')} AS frozen (READ_ONLY)")
        part=out/"claims/core=*/*.parquet"
        tmp=dest.with_suffix(".part")
        # All unmatched ground sources are supplied by the portable left join at
        # read time. Materialize only reference matches before source grouping.
        db.execute(f"""COPY (
            WITH original AS (SELECT s.member_sha256 AS physical_id,c.reference,c.is_holdout
                FROM frozen.claims m JOIN calibration.clean c USING(detection_id)
                JOIN frozen.accepted s ON m.src=s.src),
            extra AS (SELECT m.member_key AS physical_id,c.reference,c.is_holdout
                FROM read_parquet({literal(part)}) m JOIN calibration.clean c ON m.id=c.detection_id),
            associations AS (SELECT DISTINCT * FROM (SELECT * FROM original UNION ALL SELECT * FROM extra)),
            grouped AS (SELECT physical_id,count(*) AS reference_count,
                bool_or(t.reference IS NOT NULL) AS has_training,bool_or(is_holdout) AS has_holdout
                FROM associations a LEFT JOIN fit_training t USING(reference) GROUP BY physical_id)
            SELECT *,CASE WHEN reference_count>1 THEN 'multiple_reference_identities'
                WHEN has_training AND has_holdout THEN 'conflicting_roles'
                WHEN has_training THEN 'C0_training_galaxy' WHEN has_holdout THEN 'held_galaxy'
                ELSE 'training_split_unused_in_solution' END AS calibration_role FROM grouped
            ) TO {literal(tmp)} (FORMAT PARQUET,COMPRESSION ZSTD)""")
        rows=dict(db.execute("SELECT calibration_role,count(*) FROM read_parquet(?) GROUP BY 1",[str(tmp)]).fetchall())
        if rows.get("conflicting_roles",0) or not rows.get("C0_training_galaxy") or not rows.get("held_galaxy"):
            raise ValueError("Unexpected reference role or missing role evidence")
        unique=db.execute("SELECT count(DISTINCT physical_id) FROM read_parquet(?)",[str(tmp)]).fetchone()[0]
        total=85860706+sum(int(m["closed"]) for m in owner["modes"])
        if unique!=sum(rows.values()) or unique>total:
            raise ValueError("Role supplement disagrees with physical source ownership")
        rows["no_reference_member_evidence"]=total-unique
    tmp.replace(dest)
    result=dict(**ticket,ground_sources=total,roles=rows,file_sha256=digest(dest),
        scope="All finite ground sources, direct physical member overlap with the cleaned C0 reference graph. "
        "Training galaxy identities use the actual solved component indices. Sparse stored evidence has one row per matched physical source; "
        "ground_with_role restores explicit no-evidence states for every other source.")
    save_json(receipt,result)
    save_json(public,result)


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Run on a Slurm compute allocation")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
