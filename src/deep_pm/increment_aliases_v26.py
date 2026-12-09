"""Link signed, closed incremental ground members to native NSC and SDSS identities."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import duckdb

from .alias_closure_v25 import literal
from .io import digest, save_json
from .member_links_v25 import label_digest
from .paper_readout_v25 import CLOSURE
from .reference_visits_v26 import read
from .xiao_physical_keys_v25 import member_key, xiao_key


def origin(task):
    base, entry, work, claims = task
    old = base/"v2.5"
    folder = work/"links"/entry["core"]
    folder.mkdir(exist_ok=True, parents=True)
    source = Path(entry["source"])
    restored = old/"recovered_labels"/entry["core"]/"external_labels.csv"
    labels = restored if restored.is_file() else source/"external_labels.csv"
    wanted = label_digest(source,entry["source_receipt_sha256"])
    ticket = dict(labels=wanted, claims={p.name:digest(p) for p in claims}, code=digest(Path(__file__)))
    target = folder/"links.parquet"
    receipt = target.with_suffix(".json")
    if receipt.exists():
        r = read(receipt)
        if r["ticket"]!=ticket or digest(target)!=r["sha"]:
            raise ValueError("Changed member/alias evidence")
        return
    if digest(labels)!=wanted:
        raise ValueError("Native detection aliases failed the input receipt")
    file_list="["+",".join(literal(p) for p in claims)+"]"
    with TemporaryDirectory(dir=folder) as spill, duckdb.connect(
        config={"threads":"1","memory_limit":"768MB","temp_directory":spill}
    ) as db:
        db.execute(f"""CREATE TEMP TABLE evidence AS
            SELECT c.member_key,c.id,l.original_object_id AS alias
            FROM read_parquet({file_list}) c LEFT JOIN
            read_csv({literal(labels)},header=true,all_varchar=true) l ON c.id=l.detection_id""")
        n, linked, distinct = db.sql("SELECT count(*),count(alias),count(distinct id) FROM evidence").fetchone()
        if n!=linked or n!=distinct:
            raise ValueError("Incomplete or competing native member aliases")
        draft=target.with_suffix(".part")
        db.execute(f"""COPY (SELECT member_key,CASE WHEN starts_with(id,'SDSS:') THEN 'SDSS'
                    WHEN starts_with(id,'NSC:') THEN 'NSC' END AS survey,
                    alias,count(*) AS detections FROM evidence GROUP BY ALL)
                    TO {literal(draft)} (FORMAT PARQUET,COMPRESSION ZSTD)""")
    draft.replace(target)
    save_json(receipt,dict(ticket=ticket,sha=digest(target),detections=n))


def run(base, scope, workers):
    stage = base/"v2.6"
    closed=stage/"closure"/scope
    proof=read(closed/"receipt.json")
    output=stage/"identity"/scope
    output.mkdir(parents=True,exist_ok=True)
    if proof["baseline"]!=CLOSURE or digest(closed/"physical.duckdb")!=proof["catalogue_sha256"]:
        raise ValueError("Changed physical-source closure")
    expected=read(base/"v2.5/public/v25_mother_inventory_states_summary.json")
    if expected["closure_sha256"]!=CLOSURE:
        raise ValueError("Published external row inventory differs")
    parts=output/"claims"
    mark=parts/"partition.json"
    if not mark.exists():
        temp=output/("claims-"+os.environ["SLURM_JOB_ID"])
        with duckdb.connect(str(closed/"physical.duckdb"),read_only=True) as db:
            db.execute("SET threads=4")
            db.execute("SET memory_limit='8GB'")
            db.execute(f"""COPY (SELECT regexp_extract(filename,'([^/]+)[.]parquet$',1) AS core,
                member_key,unnest(ids) AS id FROM incremental_solutions) TO {literal(temp)}
                (FORMAT PARQUET, PARTITION_BY(core), COMPRESSION ZSTD)""")
        save_json(temp/"partition.json",dict(catalogue=proof["catalogue_sha256"]))
        temp.rename(parts)
    if read(mark)["catalogue"]!=proof["catalogue_sha256"]:
        raise ValueError("Changed closed catalogue for these aliases")
    registration=read(base/"v2.4/joint/registration/private_full_coordinate_plan.json")["cores"]
    by_name={e["core"]:e for e in registration}
    tasks=[]
    for directory in sorted(parts.glob("core=*")):
        files=sorted(directory.glob("*.parquet"))
        if not files:
            raise ValueError("Unexpected physical member partition")
        tasks.append((base,by_name[directory.name[5:]],output,files))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        list(pool.map(origin,tasks))
    linked = output/"links/*/links.parquet"
    old = base/"v2.5"
    dest=output/"ground_external.duckdb"
    mark=output/"receipt.json"
    if mark.is_file():
        r=read(mark)
        if r["ground"]!=proof["catalogue_sha256"] or digest(dest)!=r["database"]:
            raise ValueError("Changed identity product")
        return
    draft=output/("inventory-"+os.environ["SLURM_JOB_ID"]+".duckdb")
    counts={}
    with duckdb.connect(str(draft)) as db:
        db.execute("SET threads=4")
        db.execute("SET memory_limit='16GB'")
        db.execute(f"ATTACH {literal(old/'private_alias_closure/private_alias_inventory.duckdb')} AS n (READ_ONLY)")
        db.execute(f"ATTACH {literal(old/'private_xiao_linkage/comparison.duckdb')} AS x (READ_ONLY)")
        for survey,sql in [
            ("nsc",f"""SELECT DISTINCT m.member_key,p.id AS native FROM read_parquet({literal(linked)}) m
                       JOIN n.supported p ON m.alias=p.id WHERE m.survey='NSC'"""),
            ("xiao",f"""SELECT DISTINCT m.member_key,p.index_xiao AS native FROM
                      (SELECT member_key,{member_key('alias')} AS photo FROM read_parquet({literal(linked)})
                       WHERE survey='SDSS') m JOIN (SELECT index_xiao,{xiao_key('alias')} AS photo FROM x.xiao) p USING(photo)""")]:
            db.execute("CREATE OR REPLACE TEMP TABLE candidate AS "+sql)
            baseline, competing, key=(("n.exact_links","n.nsc_links","alias") if survey=="nsc" else
                                     ("x.accepted_links","x.candidate","index_xiao"))
            db.execute(f"""CREATE OR REPLACE TEMP VIEW prior AS
                       SELECT c.native,e.src AS v24_source,
                       CASE WHEN e.src IS NOT NULL THEN 'v24_exact'
                            WHEN b.native IS NOT NULL THEN 'competing_member_evidence'
                            ELSE 'no_previous_exact_member' END AS inventory_state
                       FROM (SELECT DISTINCT native FROM candidate) c
                       LEFT JOIN {baseline} e ON e.{key}=c.native
                       LEFT JOIN (SELECT DISTINCT {key} AS native FROM {competing}
                           SEMI JOIN (SELECT DISTINCT native FROM candidate) t ON {key}=t.native) b USING(native)""")
            # A many-alias split can represent one physical source. Retain all links
            # but give an exact one-to-one flag only when both directions and the
            # original M0 member ledger are unambiguous.
            db.execute(f"""CREATE TABLE {survey}_evidence AS
                    SELECT c.*,p.inventory_state AS old_state,p.v24_source,
                    count(*) over(partition by native) AS ground_per_native,
                    count(*) over(partition by member_key) AS native_per_ground
                    FROM candidate c JOIN prior p USING(native)""")
            db.execute(f"""CREATE VIEW {survey}_exact AS SELECT * FROM {survey}_evidence
                    WHERE ground_per_native=1 AND native_per_ground=1 AND v24_source IS NULL
                      AND old_state NOT LIKE 'competing%'""")
            counts[survey]=dict(links=db.sql(f"select count(*) from {survey}_evidence").fetchone()[0],
                exact_new=db.sql(f"select count(*) from {survey}_exact").fetchone()[0],
                baseline_exact=expected["catalogues"][survey]["states"]["v24_exact"])
        db.execute("CHECKPOINT")
    draft.replace(dest)
    receipt=dict(ground=proof["catalogue_sha256"],database=digest(dest),origins=len(tasks),counts=counts,
                 scope=scope,meaning="Reciprocal native-member identities. Unmatched published rows and multiple aliases remain explicit in the original input ledger.")
    save_json(mark,receipt)
    save_json(stage/("public/v26_alias_"+scope.replace("-","_")+"_summary.json"),receipt)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("scope",choices=["ordinary","ordinary-owners","s82","s82-owners","all","all-owners"])
    p.add_argument("workers",type=int)
    a=p.parse_args()
    if not os.getenv("SLURM_JOB_ID") or not 1<=a.workers<=int(os.environ["SLURM_CPUS_PER_TASK"]):
        p.error("Use allocated CPUs")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",a.scope,a.workers)
