"""Coalesce buffered motion evidence and join it to the signed global membership."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import duckdb

from .alias_closure_v25 import literal
from .io import read_summary, digest, save_json


def verified(item):
    core, marker = item
    record = read_summary(marker)
    p=marker.with_suffix(".parquet")
    if digest(p)!=record["sha"]:
        raise ValueError("Search shard mismatch: "+core)
    return p,record


def setup(base,pilot=False):
    w=base/"v2.8"
    out=w/("motion-evidence-pilot" if pilot else "motion-evidence")
    out.mkdir(exist_ok=True)
    master=base/"v2.7/main-production"
    closure=master/"closure"
    registry=read_summary(base/"v2.4/joint/registration/private_full_coordinate_plan.json")["cores"]
    if pilot:
        import numpy as np
        registry=[registry[i] for i in np.linspace(0,len(registry)-1,12,dtype=int)]
    checks=[(e["core"],w/"search"/(e["core"]+".json")) for e in registry]
    with ThreadPoolExecutor(max_workers=12) as pool:
        records=list(pool.map(verified,checks))
    for e,(_,r) in zip(registry,records):
        if r["binding"]["acquisition"]!=e["source_receipt_sha256"]:
            raise ValueError("Unexpected source registration")
    sig=dict(master=read_summary(master/"master_catalogue.json")["database_sha"],
             origins={p.stem:r["sha"] for p,r in records},member_manifest=digest(closure/"member_partitions.json"),
             implementation=digest(Path(__file__)))
    inputs=out/"private_inputs.json"
    if inputs.exists() and read_summary(inputs)!=sig:
        raise ValueError("Motion closure inputs changed")
    save_json(inputs,sig)
    db=duckdb.connect(str(out/"evidence.duckdb"))
    db.execute("SET threads=24")
    db.execute("SET memory_limit='84GB'")
    db.execute("SET temp_directory=?",[os.environ["TMPDIR"]])
    db.execute(f"ATTACH {literal(closure/'master.duckdb')} AS frozen (READ_ONLY)")
    files=[str(p) for p,r in records if r["rows"]]
    # Small batches bound the number of simultaneously opened Parquet footers.
    db.execute("CREATE TABLE IF NOT EXISTS search_batches(i INTEGER PRIMARY KEY)")
    for i in range(0,len(files),200):
        if db.execute("SELECT 1 FROM search_batches WHERE i=?",[i]).fetchone():
            continue
        db.read_parquet(files[i:i+200],filename=True,union_by_name=True).create_view("origin_edges",replace=True)
        sql="""SELECT * EXCLUDE(filename),regexp_extract(filename,'([^/]+)[.]parquet$',1) AS origin FROM origin_edges"""
        db.begin()
        if i==0:
            db.execute("CREATE TABLE raw_edges AS "+sql)
        else:
            db.execute("INSERT INTO raw_edges BY NAME "+sql)
        db.execute("INSERT INTO search_batches VALUES (?)",[i])
        db.commit()
    if not files:
        raise ValueError("No matched detections in this registered footprint")
    if not db.sql("SELECT count(*) FROM duckdb_tables() WHERE table_name='edges'").fetchone()[0]:
        db.execute("""CREATE TABLE edges AS SELECT * EXCLUDE(rn) FROM
           (SELECT *,row_number() OVER(PARTITION BY seed,trial,detection_id ORDER BY chi2_pred,origin) AS rn
            FROM raw_edges) s WHERE rn=1""")
        db.execute("DROP TABLE raw_edges")
    db.execute("CREATE TABLE IF NOT EXISTS wanted AS SELECT DISTINCT detection_id AS id,hash(detection_id)%128 AS bucket FROM edges")
    paths=read_summary(closure/"member_partitions.json")
    db.execute("CREATE TABLE IF NOT EXISTS raw_owner_keys(id VARCHAR,key_id BIGINT)")
    db.execute("CREATE TABLE IF NOT EXISTS owner_batches(i INTEGER PRIMARY KEY)")
    for folder in sorted({(closure/p).parent for p in paths}):
        i=int(folder.name.split("=")[1])
        if db.execute("SELECT 1 FROM owner_batches WHERE i=?",[i]).fetchone():
            continue
        db.begin()
        db.execute("""INSERT INTO raw_owner_keys SELECT DISTINCT m.id,m.key_id FROM read_parquet(?) m
            JOIN (SELECT id FROM wanted WHERE bucket=?) w USING(id)""",
            [str(folder/"*.parquet"),i])
        db.execute("INSERT INTO owner_batches VALUES (?)",[i])
        db.commit()
    db.execute("""CREATE TABLE IF NOT EXISTS owners AS WITH live AS MATERIALIZED (
               SELECT h.* FROM raw_owner_keys h SEMI JOIN frozen.accepted_ids a USING(key_id))
               SELECT l.id,p.key_id,p.physical_id,p.origin,p.size,p.status FROM live l JOIN frozen.picked p USING(key_id)""")
    n,unique=db.sql("SELECT count(*),count(DISTINCT id) FROM owners").fetchone()
    if n!=unique:
        raise ValueError("Conflicting adopted native ownership")
    db.execute("""CREATE OR REPLACE VIEW claims AS SELECT e.*,o.physical_id AS previous_id,o.size AS previous_members,
               o.origin AS previous_origin FROM edges e LEFT JOIN owners o ON e.detection_id=o.id""")
    # Materialize compact identities first. Refit only trajectories whose member
    # set can actually change, or controls needed to measure false acceptance.
    db.execute("""CREATE OR REPLACE TABLE trajectory_inventory AS
      SELECT seed,trial,any_value(route) AS route,count(*) AS visits,
        count(DISTINCT exposure_id) AS exposures,count(DISTINCT floor(2000+(observation_time-51544.5)/365.25)) AS years,
        count(*) FILTER(WHERE previous_id IS NULL) AS unowned,
        count(DISTINCT previous_id) AS prior_sources,any_value(previous_id) AS single_prior,
        max(previous_members) AS prior_size, count(DISTINCT survey) AS surveys,
        min(observation_time) AS first_mjd,max(observation_time) AS last_mjd
      FROM claims GROUP BY seed,trial""")
    stats=db.sql("""SELECT route,trial,count(*) AS tracks,sum(visits) AS visits,
           count(*) FILTER(WHERE years>=3) AS three_year,
           count(*) FILTER(WHERE years>=3 AND (prior_sources<>1 OR unowned>0 OR visits<>prior_size)) AS changed
           FROM trajectory_inventory GROUP BY route,trial ORDER BY route,trial""").fetchdf()
    save_json(out/"evidence_summary.json",dict(origins=len(registry),signed_shards=len(records),
        native_requested=db.sql("FROM wanted SELECT count(*)").fetchone()[0],owned=n,
        inputs=digest(inputs),tracks=stats.to_dict("records")))
    db.close()


if __name__=="__main__":
    if not os.environ.get("SLURM_JOB_ID"):
        raise SystemExit("Use NERSC Slurm")
    parser=ArgumentParser()
    parser.add_argument("--pilot",action="store_true")
    setup(Path(os.environ["PSCRATCH"])/"deep-proper-motion",parser.parse_args().pilot)

