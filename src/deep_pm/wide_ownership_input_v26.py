"""Stage signed finite candidates in bounded physical-member partitions."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
from uuid import uuid4

import duckdb

from .alias_closure_v25 import literal
from .io import digest, save_json
from .paper_readout_v25 import CLOSURE
from .reference_visits_v26 import read


def signature(obj):
    return sha256(json.dumps(obj,sort_keys=True,separators=(",",":")).encode()).hexdigest()


def database(temp, threads=3, gib=8):
    temp.mkdir(parents=True,exist_ok=True)
    db=duckdb.connect(config={"threads":str(threads),"memory_limit":f"{gib}GB",
                              "temp_directory":str(temp)})
    db.execute("SET preserve_insertion_order=false")
    db.execute("SET partitioned_write_max_open_files=48")
    return db


def outputs(directory, workers=1):
    paths=sorted(directory.rglob("*.parquet"))
    if workers>1 and len(paths)>1:
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=workers) as pool:
            return {str(p.relative_to(directory)):sha for p,sha in zip(paths,pool.map(digest,paths))}
    return {str(p.relative_to(directory)):digest(p) for p in paths}


def checked(directory,ticket,workers=1):
    marker=directory/"receipt.json"
    if not marker.exists():
        if directory.exists():
            raise ValueError("Unsigned published ownership stage")
        return None
    record=read(marker)
    if record["ticket"]!=ticket or record["files"]!=outputs(directory,workers):
        raise ValueError("Changed signed ownership intermediate")
    return record


def draft(directory):
    directory.parent.mkdir(parents=True,exist_ok=True)
    temp=directory.parent.parent/"unfinished"/directory.parent.name/(directory.name+"-"+uuid4().hex)
    temp.mkdir(parents=True)
    return temp


def finish(temp,directory,ticket,**fields):
    record=dict(ticket=ticket,files=outputs(temp),**fields)
    save_json(temp/"receipt.json",record)
    temp.rename(directory)
    return record


def inputs_task(task):
    work,label,entries,plan_sha,*scope=task
    out=work/(scope[0] if scope else "wide-owners")/"input"/label
    files=[]
    hashes=[]
    states=Counter()
    for e in entries:
        core=e["core"]
        original=work/"incremental"/(core+".parquet")
        boundary=work/"boundary"/original.name
        primary=read(original.with_suffix(".json"))
        secondary=read(boundary.with_suffix(".json"))
        if (digest(original)!=primary["sha256"] or primary["ticket"]["input"]!=e["source_receipt_sha256"] or
                digest(boundary)!=secondary["sha256"] or secondary["ticket"]["candidates"]!=primary["sha256"] or
                secondary["deferred"]!=primary["counts"].get("cross_owner_deferred",0)):
            raise ValueError("Invalid source or supplement")
        states.update(primary["counts"])
        states["finite_candidate"]+=secondary["with_owner"]
        states["outside_registered_footprint"]+=secondary["deferred"]-secondary["with_owner"]
        hashes.extend([primary["sha256"],secondary["sha256"]])
        files.extend([str(original),str(boundary)])
    ticket=dict(plan=plan_sha,raw=signature(hashes),duckdb=duckdb.__version__,method="finite-member-prefix-v1")
    existing=checked(out,ticket)
    if existing:
        return existing
    temp=draft(out)
    # Wide, variable-length member and covariance columns have expensive
    # per-thread partition buffers. Bound the row group and use one writer.
    with database(Path(os.environ["TMPDIR"])/("intake-"+label),threads=1,gib=32) as db:
        db.read_parquet(files,filename=True,union_by_name=True).create_view("raw")
        # Some ranges have empty boundary products. Fix their supplemental schema
        # before writing so every group has identical physical columns.
        cols={r[0] for r in db.sql("DESCRIBE raw").fetchall()}
        extras="".join(f",NULL::VARCHAR AS {c}" for c in ("owner","initial_member_key") if c not in cols)
        states_actual=Counter(dict(db.sql("SELECT status,count(*) FROM raw GROUP BY status").fetchall()))
        if +states_actual!=+states:
            raise ValueError("Signed row counts disagree with observed input rows")
        db.execute(f"""COPY (SELECT *{extras},substring(member_key,1,2) AS mb FROM raw
                       WHERE status='finite_candidate') TO {literal(temp/'data')}
                    (FORMAT PARQUET,PARTITION_BY(mb),COMPRESSION ZSTD,ROW_GROUP_SIZE 4096)""")
    return finish(temp,out,ticket,origins=len(entries),states=dict(states_actual))


def run(base):
    work=base/"v2.6"
    root=base/"v2.4/joint"
    if digest(root/"catalogue/v22_catalogue_ownership_summary.json")!=CLOSURE:
        raise ValueError("Changed frozen M0 catalogue")
    plan=root/"registration/private_full_coordinate_plan.json"
    plan_sha=digest(plan)
    entries=read(plan)["cores"]
    proofs=[read(work/f"public/v26_m0_increment_{i}_of_6_summary.json") for i in range(6)]
    if len(entries)!=18110 or any(p["registry"]!=plan_sha or p["shard"]!=i for i,p in enumerate(proofs)):
        raise ValueError("Changed signed footprint")
    tasks=[(work,f"{i//512:03d}",entries[i:i+512],plan_sha) for i in range(0,len(entries),512)]
    with ProcessPoolExecutor(max_workers=min(4,int(os.environ["SLURM_CPUS_PER_TASK"]))) as pool:
        records=list(pool.map(inputs_task,tasks))
    totals=Counter()
    for r in records:
        totals.update(r["states"])
    if sum(r["origins"] for r in records)!=len(entries):
        raise ValueError("Missing registered input origins")
    manifest=dict(plan=plan_sha,baseline=CLOSURE,raw_rows=dict(totals),duckdb=duckdb.__version__,
                  parts={label:signature(r) for (_,label,_,_),r in zip(tasks,records)})
    marker=work/"wide-owners/input.json"
    if marker.exists() and read(marker)!=manifest:
        raise ValueError("Different wide closure input manifest")
    save_json(marker,manifest)


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
