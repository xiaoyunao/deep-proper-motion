"""Partition only changed/control memberships, once, by seed sky for native field reuse."""
import argparse
import os
from pathlib import Path

import duckdb
from .alias_closure_v25 import literal
from .io import digest,read_summary,save_json


def run(base,parts):
    src=base/"v2.8/motion-evidence"
    proof=src/"evidence_summary.json"
    sig=dict(evidence=digest(proof),parts=parts,implementation=digest(Path(__file__)))
    if read_summary(proof)["origins"]!=18110:
        raise ValueError("Incomplete registered motion search")
    folder=src/"fit-inputs"
    folder.mkdir(exist_ok=True)
    mark=folder/"manifest.json"
    if mark.is_file():
        completed=read_summary(mark)
        if completed["binding"]!=sig or any(digest(folder/p)!=v for p,v in completed["files"].items()):
            raise ValueError("Changed fit input")
        return
    w=duckdb.connect()
    w.execute("SET memory_limit='76GB'")
    w.execute("SET threads=24")
    w.execute("SET temp_directory=?",[os.environ["TMPDIR"]])
    w.execute(f"ATTACH {literal(src/'evidence.duckdb')} AS e (READ_ONLY)")
    w.execute("""CREATE TEMP TABLE selected AS SELECT seed,trial FROM e.trajectory_inventory
           WHERE years>=3 AND surveys>=2 AND (trial<>'actual' OR route='gaia_holdout' OR prior_sources<>1 OR unowned>0 OR visits<>prior_size)""")
    w.execute(f"""CREATE TEMP TABLE sky_bins AS SELECT seed, hash(floor(arg_min(ra_deg,detection_id)*2)::INT,
           floor(arg_min(dec_deg,detection_id)*2)::INT)%{int(parts)} AS bucket FROM e.edges
           SEMI JOIN selected USING(seed,trial) GROUP BY seed""")
    from tempfile import mkdtemp
    dest=Path(mkdtemp(dir=folder,prefix="stage-"))/"data"
    w.execute(f"""COPY (SELECT v.*,o.physical_id AS previous_id,o.size AS previous_members,z.bucket
            FROM e.edges v SEMI JOIN selected t USING(seed,trial) JOIN sky_bins z USING(seed)
            LEFT JOIN e.owners o ON o.id=v.detection_id)
            TO {literal(dest)} (FORMAT PARQUET,COMPRESSION ZSTD,PARTITION_BY(bucket),ROW_GROUP_SIZE 8192)""")
    files={str(p.relative_to(folder)):digest(p) for p in sorted(dest.glob("*/*.parquet"))}
    save_json(mark,dict(binding=sig,files=files,selected=w.sql("SELECT count(*) FROM selected").fetchone()[0]))


if __name__=="__main__":
    if not os.environ.get("SLURM_JOB_ID"):
        raise SystemExit("Use NERSC Slurm")
    p=argparse.ArgumentParser()
    p.add_argument("--parts",type=int,default=512)
    a=p.parse_args()
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",a.parts)

