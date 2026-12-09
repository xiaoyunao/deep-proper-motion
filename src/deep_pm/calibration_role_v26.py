"""Resolve catalogue calibration roles from physical detections and the solved C0 index."""
from pathlib import Path
import os

from .alias_closure_v25 import literal
from .io import digest, save_json
from .mother_catalogue_v26 import open_mother
from .reference_visits_v26 import read


def attach_roles(db, base, core=None):
    """Expose ground_calibration_role for all ground sources, or one source core."""
    root=Path(base)/"v2.4/joint"
    graph=root/"graph/v22_global_graph_summary.json"
    binding=digest(graph)
    train=[]
    components=[]
    for proof in sorted((root/"reference").glob("component-*/v22_reference_component_summary.json")):
        record=read(proof)
        parent=proof.with_name("private_numeric_binding.json")
        numeric=read(parent)
        if digest(parent)!=record["numeric_binding_sha256"] or numeric["graph_sha256"]!=binding:
            raise ValueError("Training index and frozen group graph disagree")
        index=proof.with_name("private_reference_index.parquet")
        if digest(index)!=numeric["files"][index.name]:
            raise ValueError("Changed physical training identities")
        train.append(literal(index))
        components.append(record["component"])
    if not train or sorted(components)!=sorted(c["component"] for c in read(graph)["components"] if c["status"]=="ready"):
        raise ValueError("Missing solved reference component")
    db.execute(f"ATTACH {literal(graph.with_name('reference.duckdb'))} AS calibration (READ_ONLY)")
    db.execute("CREATE TEMP VIEW fit_training AS SELECT DISTINCT reference FROM read_parquet(["+",".join(train)+"])")
    source="m0.claims"
    frozen=""
    extra=""
    if core is not None:
        cores=read(root/"registration/private_full_coordinate_plan.json")["cores"]
        if core not in {e["core"] for e in cores}:
            raise ValueError("Unknown registered origin")
        claims=root/"catalogue/index"/core/"claims.parquet"
        if digest(claims)!=read(claims.with_name("private_index_receipt.json"))["files"]["claims.parquet"]:
            raise ValueError("Changed M0 source members")
        source=f"read_parquet({literal(claims)})"
        frozen=f"WHERE s.core={literal(core)}"
        extra=f"WHERE regexp_extract(filename,'([^/]+)[.]parquet$',1)={literal(core)}"
    db.execute(f"""CREATE TEMP VIEW role_members AS
               SELECT s.member_sha256 AS physical_id,c.detection_id FROM m0.accepted s JOIN {source} c USING(src) {frozen}
               UNION ALL SELECT member_key,unnest(ids) FROM incremental_solutions {extra}""")
    db.execute("""CREATE TEMP VIEW ground_calibration_role AS
           WITH links AS (SELECT m.physical_id,c.reference,c.is_holdout,t.reference IS NOT NULL AS trained
              FROM role_members m LEFT JOIN calibration.clean c USING(detection_id)
              LEFT JOIN fit_training t ON c.reference=t.reference),
           grouped AS (SELECT physical_id,count(DISTINCT reference) AS reference_count,
                bool_or(trained) AS has_training,coalesce(bool_or(is_holdout),false) AS has_holdout
              FROM links GROUP BY physical_id)
           SELECT *,CASE WHEN reference_count=0 THEN 'no_reference_member_evidence'
                WHEN reference_count>1 THEN 'multiple_reference_identities'
                WHEN has_training AND has_holdout THEN 'conflicting_roles'
                WHEN has_training THEN 'C0_training_galaxy' WHEN has_holdout THEN 'held_galaxy'
                ELSE 'training_split_unused_in_solution' END AS calibration_role FROM grouped""")
    return dict(graph=binding,components=components)


def run(base):
    work=base/"v2.6"
    with open_mother(base,"ordinary-owners") as db:
        db.execute("SET threads=6")
        db.execute("SET memory_limit='20GB'")
        db.execute("SET temp_directory=?", [os.environ["TMPDIR"]])
        core=db.sql("""SELECT min(regexp_extract(filename,'([^/]+)[.]parquet$',1))
                       FROM new_states WHERE unique_identity""").fetchone()[0]
        if core is None:
            raise ValueError("No finite increment in the signed ordinary cohort")
        binding=attach_roles(db,base,core)
        rows=dict(db.sql("SELECT calibration_role,count(*) FROM ground_calibration_role GROUP BY 1").fetchall())
        total=db.execute("SELECT count(*) FROM ground WHERE source_core=?",[core]).fetchone()[0]
        if not total or sum(rows.values())!=total or rows.get("conflicting_roles",0):
            raise ValueError("Reference-role readback failed the source or split denominator")
    save_json(work/"public/v26_calibration_role_readback_summary.json",dict(
        **binding,readback_sources=total,roles=rows,scope="One fixed source origin in the ordinary owner pilot. "
        "Training identities are read from every solved C0 component. Role links use exact physical detection IDs; unmatched states mean no direct member evidence."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use a Slurm compute allocation")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
