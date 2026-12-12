"""Register informative free ground tracklets before inspecting counterparts."""
from pathlib import Path
import os

import duckdb
import pyarrow as pa

from .alias_closure_v25 import literal
from .io import digest, read_summary, save_json


def run(base):
    root = base / "v2.7/main-production"
    closed = root / "closure"
    output = base / "v2.8/ground-seeds"
    output.mkdir(exist_ok=True,parents=True)
    registry = read_summary(closed / "input_binding.json")
    keydir = closed / "science-readback"
    manifest = read_summary(keydir / "key_partitions.json")
    seal = dict(closure=digest(closed/"receipt.json"), keys=digest(keydir/"key_partitions.json"),
                implementation=digest(Path(__file__)), speed_masyr=[50,2000],
                minimum_span_yr=0.8, significance=5, maximum_pm_axis_se=100)
    marker=output/"registration.json"
    if marker.exists() and read_summary(marker)!=seal:
        raise ValueError("Different search registration")
    save_json(marker,seal)
    conn=duckdb.connect()
    conn.execute("SET threads=24")
    conn.execute("SET memory_limit='60GB'")
    conn.execute("SET temp_directory=?",[os.environ["TMPDIR"]])
    conn.register("names",pa.table({"origin":sorted(registry["inputs"])}))
    counts=[]
    for i in range(32):
        dest=output/("%02d.parquet"%i)
        note=dest.with_suffix(".json")
        if note.exists():
            old=read_summary(note)
            if digest(dest)!=old["sha"]:
                raise ValueError("Changed signed ground seeds")
            counts.append(old)
            continue
        origins=[c for c, in conn.execute("SELECT origin FROM names WHERE hash(origin)%32=?",[i]).fetchall()]
        files=[str(root/"origins"/(c+".parquet")) for c in origins]
        keyfiles=[str(keydir/p) for p in manifest if ("bucket=%d/"%i) in p]
        if not keyfiles or not files:
            raise ValueError("Empty signed origin/key partition")
        conn.read_parquet(files).create_view("origin_rows",replace=True)
        conn.read_parquet(keyfiles).create_view("adopted",replace=True)
        conn.execute("""CREATE OR REPLACE TEMP TABLE candidates AS
            WITH a AS (SELECT origin,physical_id,mode,ra_deg,dec_deg,pm_e,pm_n,cov4,r,sdss_runs,nsc_nights,
                reference_epoch,span_years,maximum_group_leverage,
                sqrt(pm_e**2+pm_n**2) AS speed,cov4[6] AS ve,cov4[16] AS vn,(cov4[8]+cov4[14])/2 AS cross_en
                FROM origin_rows WHERE status='finite' AND span_years>=0.8 AND
                (sdss_runs>=2 OR nsc_nights>=3)),
            b AS (SELECT *,ve*vn-cross_en**2 AS det FROM a WHERE speed>=50 AND speed<=2000
                AND ve>0 AND vn>0 AND greatest(ve,vn)<=10000)
            SELECT * EXCLUDE(ve,vn,cross_en,det),
                sqrt(greatest(0,(pm_e**2*vn+pm_n**2*ve-2*pm_e*pm_n*cross_en)/det)) AS significance
                FROM b WHERE det>0""")
        tmp=dest.with_suffix(".part")
        conn.execute(f"""COPY (SELECT c.* FROM candidates c SEMI JOIN adopted USING(origin,physical_id)
            WHERE significance>=5) TO {literal(tmp)} (FORMAT PARQUET, COMPRESSION ZSTD)""")
        tmp.replace(dest)
        n=conn.execute("SELECT count(*) FROM read_parquet(?)",[str(dest)]).fetchone()[0]
        rec=dict(bucket=i,origins=len(origins),n=n,sha=digest(dest))
        save_json(note,rec)
        counts.append(rec)
        print(i,n,flush=True)
    save_json(output/"summary.json",dict(registration=seal,origins=sum(x["origins"] for x in counts),
              ground_tracks=sum(x["n"] for x in counts),partitions=counts))


if __name__=="__main__":
    if not os.environ.get("SLURM_JOB_ID"):
        raise SystemExit("Use NERSC Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
