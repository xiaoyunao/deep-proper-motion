"""Close production origins by common-epoch owner and actual physical detection identity."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
from tempfile import mkdtemp
from time import monotonic

import duckdb
import numpy as np

from .alias_closure_v25 import literal
from .io import digest, save_json
from .reference_visits_v26 import read


def scope_dir(root,scope):
    names={"complete":"closure","ready":"closure-ready-origins","detached":"closure-detached"}
    return root/names[scope]


def inputs(base, scope):
    w=base/"v2.7/main-production"
    plan=base/"v2.4/joint/registration/private_full_coordinate_plan.json"
    entries=read(plan)["cores"]
    candidates=w/"origins"
    present={p.stem for p in candidates.glob("*.json")}
    expected={e["core"] for e in entries}
    if not present or not present<=expected or (scope=="complete" and present!=expected):
        raise ValueError("Origin inventory does not support this closure scope")
    return w,plan,present,expected


def index_claims(db, source, offset):
    db.execute(f"""CREATE OR REPLACE TEMP TABLE clone_bucket AS
      SELECT physical_id,count(*) AS copies,
        min(COALESCE(owner,''))<>max(COALESCE(owner,''))
        OR min(COALESCE(reference_model_sha,''))<>max(COALESCE(reference_model_sha,''))
        OR coalesce(min(fit_member_sha)<>max(fit_member_sha),false)
        OR coalesce(min(status)<>max(status),false)
        OR greatest(least(max(ra_deg)-min(ra_deg),360-(max(ra_deg)-min(ra_deg))),max(dec_deg)-min(dec_deg))>3e-10
        OR greatest(max(pm_e)-min(pm_e),max(pm_n)-min(pm_n))>1e-5 AS inconsistent
      FROM {source} GROUP BY physical_id""")
    db.execute(f"""CREATE OR REPLACE TEMP TABLE pick_bucket AS
      SELECT ?::BIGINT + row_number() OVER (ORDER BY g.physical_id) AS key_id, g.* FROM (
        SELECT r.physical_id,r.origin,r.owner,r.status,r.reference_model_sha,r.ra_deg,r.dec_deg,
               r.size,c.copies,coalesce(c.inconsistent,false) AS inconsistent
        FROM {source} r JOIN clone_bucket c USING(physical_id)
        QUALIFY row_number() OVER (PARTITION BY physical_id ORDER BY (r.origin=r.owner) DESC,r.origin)=1) g""",[offset])
    n=db.sql("SELECT count(*) FROM pick_bucket").fetchone()[0]
    selected=db.sql(f"SELECT count(*) FROM {source} JOIN pick_bucket USING(physical_id,origin)").fetchone()[0]
    if n!=selected:
        raise ValueError("Repeated origin candidates for one physical-member set")
    return n


def create_index(db, output=None):
    projection="""SELECT physical_id,origin,owner,status,reference_model_sha,fit_member_sha,
                  ra_deg,dec_deg,pm_e,pm_n,list_count(ids) AS size FROM raw"""
    if output is None:
        db.execute(f"CREATE OR REPLACE TEMP VIEW claim_index_input AS {projection}")
        index_claims(db,"claim_index_input",0)
        db.execute("CREATE OR REPLACE TABLE picked AS FROM pick_bucket")
        db.execute("CREATE OR REPLACE TABLE clones AS FROM clone_bucket")
    else:
        index_dir=output/"index-spool"
        index_dir.mkdir(exist_ok=True)
        marker=index_dir/"partitions.json"
        if not marker.is_file():
            path=Path(mkdtemp(prefix="claims-",dir=index_dir))/"parts"
            db.execute(f"""COPY (SELECT *,left(physical_id,1) AS prefix FROM ({projection}))
              TO {literal(path)} (FORMAT PARQUET,PARTITION_BY(prefix),COMPRESSION SNAPPY)""")
            save_json(marker,{str(p.relative_to(index_dir)):digest(p) for p in sorted(path.glob("*/*.parquet"))})
        manifest=read(marker)
        paths=[index_dir/p for p in manifest]
        if not paths or any(digest(index_dir/p)!=sha for p,sha in manifest.items()):
            raise ValueError("Missing or changed physical identity index partitions")
        buckets=sorted({p.parent for p in paths})
        db.execute("CREATE TABLE IF NOT EXISTS identity_index_buckets(prefix VARCHAR PRIMARY KEY,n BIGINT)")
        done=dict(db.sql("SELECT prefix,n FROM identity_index_buckets").fetchall())
        offset=0
        for partition in buckets:
            if partition.name not in done:
                db.read_parquet(str(partition/"*.parquet")).create_view("claim_index_input",replace=True)
                n=index_claims(db,"claim_index_input",offset)
                db.execute("BEGIN TRANSACTION")
                db.execute("CREATE TABLE IF NOT EXISTS picked AS FROM pick_bucket LIMIT 0")
                db.execute("CREATE TABLE IF NOT EXISTS clones AS FROM clone_bucket LIMIT 0")
                db.execute("INSERT INTO picked FROM pick_bucket")
                db.execute("INSERT INTO clones FROM clone_bucket")
                db.execute("INSERT INTO identity_index_buckets VALUES (?,?)",[partition.name,n])
                db.execute("COMMIT")
                db.execute("CHECKPOINT")
                done[partition.name]=n
                print(f"Indexed {len(done)}/{len(buckets)} physical identity prefixes",flush=True)
            offset+=done[partition.name]
    db.execute("DROP TABLE IF EXISTS pick_bucket")
    db.execute("DROP TABLE IF EXISTS clone_bucket")
    if db.sql("SELECT count(*) FROM picked WHERE size<=0").fetchone()[0]:
        raise ValueError("An identity claim lacks physical evidence")
    db.execute("""CREATE OR REPLACE VIEW chosen AS SELECT p.key_id,r.*
          FROM picked p JOIN raw r USING(physical_id,origin)""")


def partitions(db, output):
    output.mkdir(exist_ok=True)
    manifest=output/"member_partitions.json"
    if manifest.exists():
        index=read(manifest)
        if any(digest(output/f)!=s for f,s in index.items()):
            raise ValueError("Changed detection claim partitions")
        return sorted(output/f for f in index)
    # A cancelled COPY cannot become part of a later receipt.
    dest=Path(mkdtemp(prefix="members-",dir=output))/"parts"
    db.execute(f"""COPY (SELECT *,hash(id)%128 AS bucket FROM
              (SELECT key_id,unnest(ids) AS id FROM chosen) s)
              TO {literal(dest)} (FORMAT PARQUET, PARTITION_BY(bucket),COMPRESSION ZSTD,ROW_GROUP_SIZE 8192)""")
    outputs=sorted(dest.glob("*/*.parquet"))
    save_json(manifest,{str(p.relative_to(output)):digest(p) for p in outputs})
    return outputs


def conflicts(db, files):
    keys={p.parent for p in files}
    db.execute("CREATE TABLE IF NOT EXISTS claim_overlap(left_id BIGINT,right_id BIGINT,n BIGINT)")
    db.execute("CREATE TABLE IF NOT EXISTS very_dense(key_id BIGINT)")
    db.execute("CREATE TABLE IF NOT EXISTS repeated_within_claim(key_id BIGINT)")
    db.execute("CREATE TABLE IF NOT EXISTS conflict_buckets(bucket VARCHAR PRIMARY KEY)")
    completed={row[0] for row in db.sql("SELECT bucket FROM conflict_buckets").fetchall()}
    for directory in sorted(keys):
        if directory.name in completed:
            continue
        hit=str(directory/"*.parquet")
        db.execute("BEGIN TRANSACTION")
        db.execute("""CREATE TEMP TABLE repeated AS SELECT id,count(*) AS n
                     FROM read_parquet(?) GROUP BY id HAVING count(*)>1""",[hit])
        db.execute("""INSERT INTO very_dense SELECT key_id FROM read_parquet(?)
                        SEMI JOIN (SELECT id FROM repeated WHERE n>64) USING(id)""",[hit])
        db.execute("""CREATE TEMP TABLE c AS SELECT key_id,id FROM read_parquet(?)
                        SEMI JOIN (SELECT id FROM repeated WHERE n<=64) USING(id)""",[hit])
        db.execute("""INSERT INTO claim_overlap SELECT a.key_id,b.key_id,count(*)
                      FROM c a JOIN c b ON a.id=b.id AND a.key_id<b.key_id GROUP BY 1,2""")
        db.execute("""INSERT INTO repeated_within_claim SELECT key_id FROM c
                      GROUP BY key_id,id HAVING count(*)>1""")
        db.execute("DROP TABLE c")
        db.execute("DROP TABLE repeated")
        db.execute("INSERT INTO conflict_buckets VALUES (?)",[directory.name])
        db.execute("COMMIT")
        if len(completed)%16==15:
            print(f"Processed {len(completed)+1}/{len(keys)} detection buckets",flush=True)
            db.execute("CHECKPOINT")
        completed.add(directory.name)
    db.execute("""CREATE OR REPLACE TABLE physical_competition AS WITH totals AS
      (SELECT left_id,right_id,sum(n) AS n FROM claim_overlap GROUP BY 1,2)
      SELECT left_id,right_id,n,CASE
          WHEN a.reference_model_sha IS DISTINCT FROM b.reference_model_sha THEN 'reference_incompatible'
          WHEN a.inconsistent OR b.inconsistent OR a.owner IS NULL OR b.owner IS NULL THEN 'inconsistent_peer'
          WHEN least(abs(a.ra_deg-b.ra_deg),360-abs(a.ra_deg-b.ra_deg))>.002
            OR abs(a.dec_deg-b.dec_deg)>.002 THEN 'position_incompatible'
          WHEN n=a.size AND n<b.size THEN 'left_subset'
          WHEN n=b.size AND n<a.size THEN 'right_subset'
          ELSE 'conflicting_members' END AS relation
      FROM totals JOIN picked a ON a.key_id=left_id JOIN picked b ON b.key_id=right_id""")
    db.execute("""CREATE OR REPLACE TABLE unresolved AS
             SELECT key_id FROM very_dense
             UNION SELECT left_id FROM physical_competition WHERE relation NOT IN ('left_subset','right_subset')
             UNION SELECT right_id FROM physical_competition WHERE relation NOT IN ('left_subset','right_subset')""")
    db.execute("""CREATE OR REPLACE TABLE subset_alias AS
      SELECT left_id AS key_id,right_id AS kept_key FROM physical_competition WHERE relation='left_subset'
      UNION ALL SELECT right_id,left_id FROM physical_competition WHERE relation='right_subset'""")
    # A conflicted larger claim cannot certify its smaller alternatives.
    db.execute("""INSERT INTO unresolved SELECT key_id FROM subset_alias
              SEMI JOIN (SELECT key_id AS kept_key FROM unresolved) USING(kept_key)""")
    db.execute("""CREATE OR REPLACE TABLE accepted_ids AS SELECT p.key_id
                FROM picked p ANTI JOIN unresolved USING(key_id) ANTI JOIN subset_alias USING(key_id)
                WHERE NOT inconsistent""")
    db.execute("""CREATE OR REPLACE VIEW accepted_unlabelled AS SELECT * FROM chosen SEMI JOIN accepted_ids USING(key_id)""")


def verify_unique_members(db,files):
    # Every repeated ID falls in one bucket. Conflict extraction records all
    # claims for IDs with >64 occurrences and every same- or cross-claim
    # repetition for other IDs. Unique IDs cannot violate this invariant.
    if db.sql("SELECT count(*) FROM conflict_buckets").fetchone()[0]!=len({p.parent for p in files}):
        raise ValueError("The physical-member uniqueness audit lacks detection buckets")
    if db.sql("""SELECT key_id FROM very_dense SEMI JOIN accepted_ids USING(key_id)
                 UNION ALL SELECT key_id FROM repeated_within_claim SEMI JOIN accepted_ids USING(key_id)
                 UNION ALL SELECT left_id FROM claim_overlap
                   SEMI JOIN accepted_ids l ON l.key_id=left_id
                   SEMI JOIN accepted_ids r ON r.key_id=right_id LIMIT 1""").fetchone():
        raise ValueError("A retained physical detection is duplicated")


def source_roles(db, base, root, files):
    """Label published object roles from the actual rebuilt reference memberships."""
    full=root/"graph/reference.duckdb"
    small=base/"v2.7/reference-cost/graph/reference.duckdb"
    old=base/"v2.4/joint/graph/reference.duckdb"
    for tag,path in [("full_ref",full),("small_ref",small),("prior_ref",old)]:
        db.execute(f"ATTACH {literal(path)} AS {tag} (READ_ONLY)")
    flagged=base/"v2.7/reference-flags/*.parquet"
    db.execute("""CREATE TEMP TABLE physical_members AS
                 SELECT key_id,id,list_contains(fit_ids,id) AS shared_fit
                 FROM (SELECT key_id,fit_ids,unnest(ids) AS id FROM accepted_unlabelled) s""")
    db.execute("""CREATE OR REPLACE TABLE calibration_roles AS WITH
        training AS (SELECT detection_id,reference FROM full_ref.active
                     UNION ALL SELECT detection_id,reference FROM small_ref.active),
        holdings AS (SELECT detection_id,reference FROM prior_ref.clean
                     ANTI JOIN (SELECT DISTINCT detection_id FROM read_parquet(?)) b USING(detection_id)
                     WHERE is_holdout),
        roles AS (SELECT m.key_id,t.reference,true AS training,m.shared_fit FROM physical_members m
                  JOIN training t ON t.detection_id=m.id
          UNION ALL SELECT m.key_id,h.reference,false AS training,false AS shared_fit
                    FROM physical_members m JOIN holdings h ON h.detection_id=m.id)
        SELECT key_id,bool_or(training) AS used_reference,bool_or(NOT training) AS held_reference,
               bool_or(shared_fit) AS direct_fit_training_overlap,
               count(DISTINCT reference) AS reference_count FROM roles GROUP BY 1""",[str(flagged)])
    db.execute("DROP TABLE physical_members")
    db.execute("""CREATE OR REPLACE VIEW master AS SELECT a.* EXCLUDE(owner),
               coalesce(a.owner,a.origin) AS owner,
               CASE WHEN a.owner IS NULL THEN 'formal_position_outside_registered_footprint'
                    WHEN a.owner<>a.origin THEN 'transferred_to_registered_core'
                    ELSE 'registered_acquisition_core' END AS ownership_status,
               a.pm_e AS pmra,a.pm_n AS pmdec,
               coalesce(r.used_reference,false) AS reference_used,coalesce(r.held_reference,false) AS holdout_reference,
               coalesce(r.reference_count,0) AS reference_count,
               CASE WHEN r.direct_fit_training_overlap THEN 'conditional; shared reference self-inclusion cross covariance omitted'
                    ELSE 'conditional; synchronized common reference covariance' END AS covariance_convention
               FROM accepted_unlabelled a LEFT JOIN calibration_roles r USING(key_id)""")


def run(base,scope):
    t=monotonic()
    root,plan,present,expected=inputs(base,scope)
    output=scope_dir(root,scope)
    output.mkdir(exist_ok=True)
    receipt=output/"receipt.json"
    pending=output/"input_binding.json"
    if scope=="ready" and pending.exists():
        registered=set(read(pending)["inputs"])
        if not registered<=present:
            raise ValueError("A retained origin is missing from the frozen readout scope")
        present=registered
    origin=root/"origins"
    from .production_targets_v27 import context, reference_binding
    comps,models,reference,model=context(base,scope=="detached")
    signatures={}
    files=[]
    preclosure_status=Counter()
    def validate_origin(core):
        ticket=origin/(core+".json")
        origin_receipt=read(ticket)
        if (origin_receipt["model"]!=model or
                origin_receipt["reference"]!=reference_binding(origin_receipt["reference_groups"],comps,models)):
            raise ValueError("Origin physical group reference differs from the adopted model")
        for suffix in (".parquet",".ledger.parquet"):
            p=origin/(core+suffix)
            if digest(p)!=origin_receipt[p.name]:
                raise ValueError("Origin table or diagnostic member ledger changed")
        return core,digest(ticket),origin_receipt["counts"]

    with ThreadPoolExecutor(max_workers=12) as executor:
        for core,signature,counts in executor.map(validate_origin,sorted(present)):
            preclosure_status.update(counts)
            signatures[core]=signature
            files.append(str(origin/(core+".parquet")))
    binding=dict(reference=reference,registry=digest(plan),inputs=signatures,code=digest(Path(__file__)),scope=scope)
    if receipt.exists():
        previous=read(receipt)
        if previous["binding"]!=binding:
            raise ValueError("A completed closure has a different origin scope")
        if digest(output/"master.duckdb")!=previous["duckdb_sha"]:
            raise ValueError("Changed completed master database")
        return
    if pending.exists() and read(pending)!=binding:
        raise ValueError("Interrupted identity closure has different physical inputs")
    if not pending.exists():
        save_json(pending,binding)
    timings=dict(read_input_signatures=monotonic()-t)
    with duckdb.connect(str(output/"master.duckdb")) as db:
        db.execute("SET threads=?",[48 if scope=="complete" else 32])
        db.execute("SET memory_limit=?",["280GB" if scope=="complete" else "96GB"])
        db.execute("SET enable_progress_bar=false")
        db.execute("SET preserve_insertion_order=false")
        db.execute("SET temp_directory=?",[os.environ["TMPDIR"]])
        db.read_parquet(files).create_view("raw",replace=True)
        db.execute("CREATE TABLE IF NOT EXISTS closure_phases(stage VARCHAR PRIMARY KEY,seconds DOUBLE NOT NULL)")
        completed=dict(db.sql("SELECT stage,seconds FROM closure_phases").fetchall())

        def phase(stage,work,*,readback=False):
            if stage in completed:
                timings[stage]=completed[stage]
                return work() if readback else None
            start=monotonic()
            result=work()
            timings[stage]=monotonic()-start
            db.execute("INSERT INTO closure_phases VALUES (?,?)",[stage,timings[stage]])
            db.execute("CHECKPOINT")
            print(f"{stage}: {timings[stage]:.1f} seconds",flush=True)
            return result

        phase("source_and_clone_index",lambda:create_index(db,output if scope=="complete" else None))
        claims=phase("partition_physical_members",lambda:partitions(db,output),readback=True)
        phase("resolve_member_competition",lambda:conflicts(db,claims))
        phase("reference_role_join",lambda:source_roles(db,base,root,claims))
        phase("unique_detection_audit",lambda:verify_unique_members(db,claims))
        start=monotonic()
        if db.sql("""SELECT count(*) FROM master WHERE pm_e IS NOT NULL AND
                    (reference_epoch<>2015.5 OR len(cov4)<>16 OR reference_model_sha IS NULL)""").fetchone()[0]:
            raise ValueError("A finite source lacks the adopted covariance or epoch")
        counts=db.sql("""SELECT mode,status,mag_status,count(*) AS n,count(pm_e) AS finite,
                    count(*) FILTER(WHERE r>=23 AND r<23.5) AS faint_tail FROM master GROUP BY ALL""").fetchdf()
        summaries=dict(master=int(counts.n.sum()),finite=int(counts.finite.sum()),
                       modes=counts.to_dict("records"),
                       owner_count=db.sql("SELECT count(DISTINCT owner) FROM master").fetchone()[0],
                       ownership=db.sql("""SELECT ownership_status,mode,count(*) AS n,
                             count(*) FILTER(WHERE span_years<1/365.25 AND pm_e IS NOT NULL) AS subday_fits,
                             approx_quantile(span_years,.5) AS median_baseline_year
                             FROM master GROUP BY ALL""").fetchdf().astype(object).replace({np.nan:None}).to_dict("records"),
                       candidate_count=db.sql("SELECT count(*) FROM raw").fetchone()[0],
                       outside=db.sql("SELECT count(*) FROM picked WHERE owner IS NULL").fetchone()[0],
                       exact_aliases=db.sql("SELECT sum(copies-1) FROM clones").fetchone()[0],
                       actual_reference_training_sources=db.sql("SELECT count(*) FROM master WHERE reference_used").fetchone()[0],
                       conflicting=db.sql("SELECT count(DISTINCT key_id) FROM unresolved").fetchone()[0])
        db.execute("CHECKPOINT")
        timings["invariants_counts_and_checkpoint"]=monotonic()-start
    summary=dict(summaries,measured_origins=len(present),registered_origins=len(expected),
                 origin_status_totals=preclosure_status,
                 io_bytes=sum(p.stat().st_size for p in claims),graph=reference,timings=timings,
                 database_bytes=(output/"master.duckdb").stat().st_size,
                 elapsed_seconds=monotonic()-t,
                 scope="Complete master" if scope=="complete" else "Closed retained production partitions, excluding unprocessed origin claims. Not full-footprint science.")
    save_json(receipt,dict(binding=binding,summary=summary,duckdb_sha=digest(output/"master.duckdb")))
    save_json(base/"v2.7/public"/f"v27_production_closure_{scope}_summary.json",summary)


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use NERSC Slurm")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("scope",choices=["complete","ready","detached"])
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",p.parse_args().scope)
