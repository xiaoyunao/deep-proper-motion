"""Partition accepted physical detections by source origin without unbounded open files."""
from concurrent.futures import ProcessPoolExecutor
import os
from pathlib import Path

import pyarrow.parquet as pq

from .increment_aliases_v26 import run as link_sources
from .io import digest,save_json
from .reference_visits_v26 import read
from .wide_ownership_input_v26 import checked,database,draft,finish,signature
from .wide_ownership_v26 import copy,parquet


def partition(task):
    dest,phase,paths,bind=task
    ticket=dict(input=bind,stage=phase,version=1)
    current=checked(dest,ticket)
    if current:
        return current
    temp=draft(dest)
    with database(Path(os.environ["TMPDIR"])/phase/dest.name,threads=3,gib=8) as db:
        src=parquet(paths)
        if phase=="banks":
            # All rows of one origin must enter the same bank. Identity is still
            # the exact original detection string and exact physical member key.
            db.execute("SET partitioned_write_max_open_files=256")
            members=f"""SELECT regexp_extract(filename,'([^/]+)[.]parquet$',1) AS core,
                       member_key,unnest(ids) AS id FROM {src} WHERE unique_identity"""
            copy(db,f"SELECT *,hash(core)%256 AS bank FROM ({members}) m",temp/"data","bank")
            expected=db.sql(f"SELECT sum(len(ids)) FROM {src} WHERE unique_identity").fetchone()[0] or 0
        else:
            db.execute("SET partitioned_write_max_open_files=256")
            count=db.sql("SELECT count(DISTINCT core) FROM "+src).fetchone()[0]
            if count>256:
                raise ValueError("Source group exceeds open-file budget")
            copy(db,"SELECT member_key,id,core FROM "+src,temp/"data","core")
            expected=sum(pq.ParquetFile(p).metadata.num_rows for p in paths)
    actual=sum(pq.ParquetFile(p).metadata.num_rows for p in temp.rglob("*.parquet"))
    if expected!=actual:
        raise ValueError("Accepted member partition lost detections")
    return finish(temp,dest,ticket,rows=actual)


def build(base):
    work=base/"v2.6"
    closed=work/"closure/all-owners"
    scope=work/"identity/all-owners"
    parts=scope/"claims"
    r=read(closed/"receipt.json")
    if digest(closed/"physical.duckdb")!=r["catalogue_sha256"]:
        raise ValueError("Different physical catalogue")
    if (parts/"partition.json").exists():
        if read(parts/"partition.json")["catalogue"]!=r["catalogue_sha256"]:
            raise ValueError("Changed source ownership since member partitioning")
        return
    import duckdb
    with duckdb.connect(str(closed/"physical.duckdb"),read_only=True) as db:
        signed=db.sql("SELECT path,sha256 FROM signed_parts ORDER BY path").fetchall()
    files=[Path(p) for p,_ in signed]
    if len(files)!=r["bound_partitions"]:
        raise ValueError("Missing final ownership partition")
    stage=scope/"bounded-claims"
    records=[]
    with ProcessPoolExecutor(max_workers=6) as pool:
        tasks=[]
        for i in range(0,len(files),16):
            block=files[i:i+16]
            checks=[v for _,v in signed[i:i+16]]
            tasks.append((stage/"banks"/f"{i//16:03d}","banks",block,signature([r["part_manifest"],checks])))
        records=list(pool.map(partition,tasks))
        n=sum(p["rows"] for p in records)
        marker=signature([signature(q) for q in records])
        banks=sorted({p.name for p in (stage/"banks").glob("???/data/bank=*")})
        tasks=[(stage/"origins"/bank,"origins",sorted((stage/"banks").glob("???/data/"+bank+"/*.parquet")),
                marker) for bank in banks]
        per_origin=list(pool.map(partition,tasks))
    if n!=sum(p["rows"] for p in per_origin):
        raise ValueError("Member bank counts disagree")
    temp=draft(parts)
    for bank,proof in zip(banks,per_origin):
        directory=stage/"origins"/bank
        for f in proof["files"]:
            source=directory/f
            out=temp/source.parent.name
            out.mkdir(exist_ok=True)
            os.link(source,out/source.name)
    if sum(pq.ParquetFile(f).metadata.num_rows for f in temp.glob("core=*/*.parquet"))!=n:
        raise ValueError("Final source-core links do not conserve member rows")
    save_json(temp/"partition.json",dict(catalogue=r["catalogue_sha256"],rows=n,
              stages=signature([signature(p) for p in per_origin])))
    temp.rename(parts)


if __name__=="__main__":
    import sys
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    base=Path(os.environ["PSCRATCH"])/"deep-proper-motion"
    build(base)
    link_sources(base,"all-owners",int(sys.argv[1]))
