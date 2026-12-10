"""Read back complete finite and native populations with bounded exact-key joins."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import os
from pathlib import Path

import duckdb

from .identity_buckets_v26 import bucket_files,segments,rows_to
from .io import digest,save_json
from .mother_catalogue_v26 import open_mother
from .reference_visits_v26 import read
from .wide_ownership_v26 import parquet
from .wide_ownership_input_v26 import signature


def resolve(db,temp,k,root):
    prior=bucket_files(root,"old",k)
    parent=bucket_files(root,"parent",k)
    evidence=parquet([root/"evidence"/str(k)/"evidence.parquet"])
    # Resolve from the published bidirectional table, independently of the
    # earlier temporary aggregates used in constructing it.
    db.execute(f"""CREATE TEMP VIEW inc AS SELECT native,
             max(member_key) FILTER(WHERE ground_per_native=1 AND native_per_ground=1
                 AND v24_source IS NULL AND old_state NOT LIKE 'competing%') AS new_ground_key,
             count(*) AS degree,max(ground_per_native) AS advertised FROM {evidence} GROUP BY native""")
    if db.sql("SELECT count(*) FROM inc WHERE degree<>advertised").fetchone()[0]:
        raise ValueError("Published native degree changed")
    db.execute(f"""CREATE TEMP VIEW old_readback AS SELECT native,max(src) FILTER(WHERE exact) AS v24_source
               FROM {prior} GROUP BY native""")
    query=f"""SELECT coalesce(i.native,o.native) AS native,o.v24_source,i.new_ground_key,
             CASE WHEN i.new_ground_key IS NOT NULL THEN 'increment_exact'
                  WHEN i.native IS NOT NULL THEN 'competing_members'
                  WHEN o.v24_source IS NOT NULL THEN 'frozen_exact'
                  ELSE 'competing_members' END AS state FROM inc i FULL JOIN old_readback o USING(native)"""
    dest=temp/"resolution.parquet"
    rows_to(db,query,dest)
    table=parquet([dest])
    counts=db.sql(f"""SELECT coalesce(s.state,CASE WHEN p.published THEN 'published_nsc_only' ELSE 'unresolved' END)
             AS outcome,count(*) AS n,count(*) FILTER(WHERE s.state='increment_exact' AND new_ground_key IS NOT NULL
             OR s.state='frozen_exact' AND v24_source IS NOT NULL) AS linked
             FROM {parent} p LEFT JOIN {table} s USING(native) GROUP BY outcome""").fetchall()
    if any(linked!=(n if state in ("increment_exact","frozen_exact") else 0) for state,n,linked in counts):
        raise ValueError("Native archival state and physical evidence disagree")
    return dict(counts={state:n for state,n,_ in counts})


def lineage(task):
    base,entries=task
    w=base/"v2.6"
    if not entries:return 0
    raw=[str(w/"incremental"/(e["core"]+".parquet")) for e in entries]
    supplement=[str(w/"boundary"/(e["core"]+".parquet")) for e in entries]
    with duckdb.connect(config={"threads":"1","memory_limit":"4GB"}) as db:
        for name,paths in (("a",raw),("b",supplement)):
            db.read_parquet(paths,filename=True,union_by_name=True).create_view(name)
        src="regexp_extract(filename,'([^/]+)[.]parquet$',1) AS core"
        db.execute(f"CREATE TEMP TABLE akey AS SELECT {src},member_key AS key FROM a WHERE status='cross_owner_deferred'")
        if "initial_member_key" in {r[0] for r in db.sql("DESCRIBE b").fetchall()}:
            db.execute(f"CREATE TEMP TABLE bkey AS SELECT {src},initial_member_key AS key FROM b")
        else:
            if db.sql("SELECT count(*) FROM b").fetchone()[0]:
                raise ValueError("Nonempty boundary supplement lacks initial identity")
            db.execute("CREATE TEMP TABLE bkey AS SELECT * FROM akey LIMIT 0")
        for left,right in (("akey","bkey"),("bkey","akey")):
            if db.sql(f"SELECT count(*) FROM (SELECT * FROM {left} EXCEPT ALL SELECT * FROM {right})").fetchone()[0]:
                raise ValueError("Terminal and initial physical candidates differ")
        return db.sql("SELECT count(*) FROM akey").fetchone()[0]


def run(base):
    w=base/"v2.6"
    out=w/"identity/all-owners"
    owner=w/"closure/all-owners/receipt.json"
    ground=read(owner)
    ident=read(out/"receipt.json")
    if ident["ground"]!=ground["catalogue_sha256"] or digest(out/"ground_external.duckdb")!=ident["database"]:
        raise ValueError("Changed native or ground catalogue")
    inventory=base/"v2.5/public/v25_mother_inventory_states_summary.json"
    old=read(inventory)
    native={}
    stamps={}
    for cat,key in (("nsc","id"),("xiao","index_xiao")):
        root=out/("compiled-"+cat)
        sign,parts=segments(root,"resolution",ident["parts"][cat],resolve,(root,),4,memory=12)
        counts=Counter()
        for r in parts:counts.update(r["counts"])
        parent=old["catalogues"][cat]["parent"]
        if sum(counts.values())!=parent or dict(counts)!=ident["native_states"][cat]:
            raise ValueError("Independent native-source accounting failed")
        native[cat]=dict(parent=parent,key=key,states=dict(counts))
        stamps[cat]=sign
    with open_mother(base,"all-owners") as db:
        db.execute("SET threads=6")
        db.execute("SET memory_limit='20GB'")
        states=db.sql("""SELECT solution_provenance,mode,count(*),sum(recommended_long_joint::INT)
                      FROM ground GROUP BY ALL ORDER BY 1,2""").fetchall()
        unresolved=dict(db.sql("SELECT status,count(*) FROM inputs WHERE status<>'finite_candidate' GROUP BY status").fetchall())
        # All canonical member sets in this release had one claimant. This
        # allows each in-footprint boundary row to be counted in its final state.
        copies=db.sql("SELECT sum(copies-1) FROM new_states").fetchone()[0]
        if copies!=0:
            raise ValueError("Boundary dispositions require per-copy accounting for this release")
        deferred=dict(db.sql("""SELECT CASE WHEN unique_identity THEN 'unique_ground' ELSE 'competing_ground' END,count(*)
                  FROM new_states WHERE contains(filename,'/boundary/') GROUP BY 1""").fetchall())
    total=85860706+sum(m["closed"] for m in ground["modes"])
    if sum(r[2] for r in states)!=total or unresolved!={k:v for k,v in ground["states"].items() if k!="finite_candidate"}:
        raise ValueError("Actual and signed ground or candidate row totals differ")
    entries=read(base/"v2.4/joint/registration/private_full_coordinate_plan.json")["cores"]
    with ProcessPoolExecutor(max_workers=4) as pool:
        n=sum(pool.map(lineage,[(base,entries[i:i+128]) for i in range(0,len(entries),128)]))
    deferred["outside_registered_footprint"]=unresolved["outside_registered_footprint"]
    if n!=sum(deferred.values()) or n!=unresolved["cross_owner_deferred"]:
        raise ValueError("Deferred lineage did not conserve initial candidates")
    save_json(out/"resolution.json",dict(parts=stamps,identity=digest(out/"receipt.json"),ownership=ident["ground"]))
    result=dict(native=native,ground=[dict(provenance=p,mode=m,n=count,long_joint=q) for p,m,count,q in states],
                input_exit_rows=unresolved,final_boundary_disposition=deferred,closure_sha256=digest(owner),
                identity_sha256=digest(out/"receipt.json"),native_inventory_sha256=digest(inventory),
                resolution_sha256=digest(out/"resolution.json"),
                meaning="Native archive rows can overlap. Their status is derived from measured member evidence in both directions. "
                "Physical finite solutions are counted separately from archive rows and unevaluable candidates. "
                "Every cross-owner initial key is compared in both directions with its terminal supplement.")
    save_json(w/"public/v26_mother_audit_all_owners_summary.json",result)


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):raise SystemExit("Use Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
