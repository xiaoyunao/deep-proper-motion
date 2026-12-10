"""Bounded exact-key joins for the final full-footprint identity ledgers."""
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from collections import Counter
from functools import partial
import inspect
import os
from pathlib import Path

import duckdb
import pyarrow.parquet as pq

from .alias_closure_v25 import literal
from .io import digest,save_json
from .reference_visits_v26 import read
from .wide_ownership_input_v26 import checked,database,draft,finish,signature
from .wide_ownership_v26 import parquet

NBUCKET=128


def shards(db,query,dest,column):
    db.execute(f"""COPY (SELECT q.*,hash({column})%{NBUCKET} AS bin FROM ({query}) q) TO {literal(dest)}
             (FORMAT PARQUET,PARTITION_BY(bin),COMPRESSION ZSTD,ROW_GROUP_SIZE 8192)""")


def rows_to(db,query,dest):
    db.execute(f"COPY ({query}) TO {literal(dest)} (FORMAT PARQUET,COMPRESSION ZSTD,ROW_GROUP_SIZE 16384)")


def segment(root,name,key,binding,operation,arguments,threads=1,memory=16):
    directory=root/name/str(key)
    ticket=dict(stage=name,key=str(key),input=binding,duckdb=duckdb.__version__,
                code=signature([inspect.getsource(f) for f in (operation,shards,rows_to)]))
    existing=checked(directory,ticket,workers=8 if key=="all" else 1)
    if existing:
        return existing
    temp=draft(directory)
    with database(Path(os.environ["TMPDIR"])/root.name/name/str(key),threads=threads,gib=memory) as db:
        db.execute(f"SET partitioned_write_max_open_files={NBUCKET}")
        result=operation(db,temp,*arguments)
    return finish(temp,directory,ticket,**result)


def segments(root,name,binding,operation,args,workers=6,memory=12):
    job=partial(segment,root,name,binding=binding,operation=operation,memory=memory)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures=[pool.submit(job,k,arguments=(k,*args)) for k in range(NBUCKET)]
        receipts=[f.result() for f in futures]
    return signature([signature(r) for r in receipts]),receipts


def bucket_files(root,stage,key):
    paths=sorted((root/stage).glob(f"*/data/bin={key}/*.parquet"))
    if not paths:
        raise ValueError(f"Missing expected evidence inputs for {stage} bucket {key}")
    return parquet(paths)


def native_connection(db,base):
    old=base/"v2.5"
    db.execute(f"ATTACH {literal(old/'private_alias_closure/private_alias_inventory.duckdb')} AS n (READ_ONLY)")
    db.execute(f"ATTACH {literal(old/'private_xiao_linkage/comparison.duckdb')} AS x (READ_ONLY)")


def inputs(db,temp,base,survey,kind):
    from .xiao_physical_keys_v25 import member_key,xiao_key
    native_connection(db,base)
    glob=base/"v2.6/identity/all-owners/links/*/links.parquet"
    is_nsc=survey=="nsc"
    cat="n.supported" if is_nsc else "x.xiao"
    native="id" if is_nsc else "index_xiao"
    if kind=="members":
        lookup="alias" if is_nsc else member_key("alias")
        src=f"SELECT member_key,{lookup} AS lookup_key FROM read_parquet({literal(glob)}) WHERE survey={literal('NSC' if is_nsc else 'SDSS')}"
        query="SELECT * FROM ("+src+") WHERE lookup_key IS NOT NULL"
        column="lookup_key"
    elif kind=="lookup":
        lookup="id" if is_nsc else xiao_key("alias")
        query=f"SELECT {native} AS native,{lookup} AS lookup_key FROM {cat} WHERE ({lookup}) IS NOT NULL"
        column="lookup_key"
    elif kind=="parent":
        published="official_has_finite_pm" if is_nsc else "false"
        query=f"SELECT {native} AS native,{published} AS published FROM {cat}"
        column="native"
    elif kind=="old":
        exact,key,prior=("n.exact_links","alias","n.nsc_links") if is_nsc else ("x.accepted_links","index_xiao","x.candidate")
        query=f"SELECT {key} AS native,src,true AS exact FROM {exact} UNION ALL SELECT {key},NULL::BIGINT,false FROM {prior}"
        column="native"
    else:
        raise ValueError(kind)
    shards(db,query,temp/"data",column)
    return {}


def candidate(db,temp,k,root):
    left=bucket_files(root,"members",k)
    right=bucket_files(root,"lookup",k)
    query=f"SELECT DISTINCT m.member_key,p.native FROM {left} AS m JOIN {right} AS p USING(lookup_key)"
    shards(db,query,temp/"data","member_key")
    return {}


def per_member(db,temp,k,root):
    src=bucket_files(root,"candidate",k)
    # A Xiao native index with several possible archive encodings still
    # contributes only one member/native pair in this direction.
    query=f"""SELECT *,count(*) OVER (PARTITION BY member_key) AS native_per_ground
            FROM (SELECT DISTINCT member_key,native FROM {src})"""
    shards(db,query,temp/"data","native")
    return {}


def evidence(db,temp,k,root):
    src=bucket_files(root,"per_member",k)
    parent=bucket_files(root,"parent",k)
    prior=bucket_files(root,"old",k)
    db.execute(f"""CREATE TEMP TABLE old AS SELECT native,max(src) FILTER(WHERE exact) AS v24_source,
               count(*) FILTER(WHERE exact) AS nexact FROM {prior} GROUP BY native""")
    if db.sql("SELECT count(*) FROM old WHERE nexact>1").fetchone()[0]:
        raise ValueError("Ambiguous old exact native-source link")
    db.execute(f"""CREATE TEMP TABLE e AS SELECT c.*,o.v24_source,
             CASE WHEN v24_source IS NOT NULL THEN 'v24_exact' WHEN o.native IS NOT NULL THEN 'competing_member_evidence'
                  ELSE 'no_previous_exact_member' END AS old_state,
             count(*) OVER (PARTITION BY c.native) AS ground_per_native
             FROM {src} c LEFT JOIN old o USING(native)""")
    rows_to(db,"SELECT * FROM e",temp/"evidence.parquet")
    condition="ground_per_native=1 AND native_per_ground=1 AND v24_source IS NULL AND old_state NOT LIKE 'competing%'"
    db.execute("CREATE TEMP TABLE added AS SELECT native,max(member_key) FILTER(WHERE "+condition+") AS new_ground_key FROM e GROUP BY native")
    # The original native ledgers can contain repeated archive rows. Preserve
    # their multiplicity when counting and keep all conflicting claims explicit.
    result=db.sql(f"""SELECT CASE WHEN a.native IS NOT NULL AND a.new_ground_key IS NULL THEN 'competing_members'
                WHEN a.new_ground_key IS NOT NULL THEN 'increment_exact'
                WHEN o.v24_source IS NOT NULL THEN 'frozen_exact' WHEN o.native IS NOT NULL THEN 'competing_members'
                WHEN p.published THEN 'published_nsc_only' ELSE 'unresolved' END AS state,count(*)
                FROM {parent} p LEFT JOIN old o USING(native) LEFT JOIN added a USING(native) GROUP BY state""").fetchall()
    n,exact=db.sql("SELECT count(*),count(*) FILTER(WHERE "+condition+") FROM e").fetchone()
    return dict(rows=n,exact=exact,states=dict(result))


def source_binding(base):
    work=base/"v2.6"
    out=work/"identity/all-owners"
    owner=read(work/"closure/all-owners/receipt.json")
    registry=read(out/"claims/partition.json")
    if registry["catalogue"]!=owner["catalogue_sha256"]:
        raise ValueError("Source and member receipts disagree")
    claims=sorted((out/"claims").glob("core=*"))
    def verify_origin(group):
        folder=out/"links"/group.name[5:]
        record=read(folder/"links.json")
        if digest(folder/"links.parquet")!=record["sha"]:
            raise ValueError("Changed origin identity evidence")
        return signature(record)
    with ThreadPoolExecutor(max_workers=12) as pool:
        keys=list(pool.map(verify_origin,claims))
    return owner,signature([signature(registry),*keys]),len(keys)


def run(base,workers=6):
    work=base/"v2.6"
    out=work/"identity/all-owners"
    owner,bind,n=source_binding(base)
    old=read(base/"v2.5/public/v25_mother_inventory_states_summary.json")
    results={}
    state_counts={}
    signed={}
    for survey in ("nsc","xiao"):
        root=out/("compiled-"+survey)
        sources=[]
        for name in ("members","lookup","parent","old"):
            rec=segment(root,name,"all",bind,inputs,(base,survey,name),memory=22)
            sources.append(signature(rec))
        join,_=segments(root,"candidate",signature(sources),candidate,(root,),workers)
        reverse,_=segments(root,"per_member",join,per_member,(root,),workers)
        key,recs=segments(root,"evidence",signature([reverse,*sources]),evidence,(root,),workers)
        signed[survey]=key
        counts=Counter()
        for r in recs: counts.update(r["states"])
        if sum(counts.values())!=old["catalogues"][survey]["parent"]:
            raise ValueError("Native input counts changed in "+survey)
        results[survey]=dict(links=sum(r["rows"] for r in recs),exact_new=sum(r["exact"] for r in recs),
                baseline_exact=old["catalogues"][survey]["states"]["v24_exact"])
        state_counts[survey]=dict(counts)
        print("NATIVE FINISHED",survey,results[survey],flush=True)
    dest=out/"ground_external.duckdb"
    draft_db=out/("bounded-identity-"+os.environ["SLURM_JOB_ID"]+".duckdb")
    mark=out/"receipt.json"
    if mark.is_file():
        prev=read(mark)
        if prev.get("parts")!=signed or digest(dest)!=prev["database"]:raise ValueError("Changed native member publication")
        return
    with duckdb.connect(str(draft_db)) as db:
        for survey in results:
            files=sorted((out/("compiled-"+survey)/"evidence").glob("*/evidence.parquet"))
            src=parquet(files)
            db.execute(f"CREATE VIEW {survey}_evidence AS SELECT * FROM {src}")
            db.execute(f"CREATE VIEW {survey}_exact AS SELECT * FROM {src} WHERE ground_per_native=1 AND native_per_ground=1 AND v24_source IS NULL AND old_state NOT LIKE 'competing%'")
            if db.sql(f"SELECT count(*) FROM {survey}_exact").fetchone()[0]!=results[survey]["exact_new"]:
                raise ValueError("Published reciprocal link census differs")
    draft_db.replace(dest)
    result=dict(ground=owner["catalogue_sha256"],database=digest(dest),origins=n,counts=results,parts=signed,
                scope="all-owners",native_states=state_counts,
                meaning="Exact source/native evidence after full bidirectional counts. Archive rows with multiple claims retain ambiguity.")
    save_json(mark,result)
    save_json(work/"public/v26_alias_all_owners_summary.json",result)


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):raise SystemExit("Use Slurm")
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit",action="store_true")
    parser.add_argument("--workers",type=int,default=6)
    args=parser.parse_args()
    base=Path(os.environ["PSCRATCH"])/"deep-proper-motion"
    if not 1<=args.workers<=24:
        parser.error("Use one to 24 bounded archive workers")
    run(base,args.workers)
    if args.audit:
        from .bounded_mother_audit_v26 import run as audit
        audit(base)
