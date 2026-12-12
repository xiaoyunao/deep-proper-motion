"""Measure spurious high measured PM among same-master stationary controls."""
import os
from pathlib import Path

import duckdb

from .alias_closure_v25 import literal
from .io import digest, read_summary, save_json
from .stripe82_comparison_v24 import binomial


def speed_counts(db, sample):
    rows = db.sql(f"""
        WITH measured AS (
          SELECT mode, CASE WHEN r IS NULL THEN 'unknown' WHEN r < 21 THEN '<21'
             WHEN r < 22 THEN '21-22' WHEN r < 23 THEN '22-23' ELSE '23-23.5' END AS magnitude,
             sqrt(pm_e*pm_e+pm_n*pm_n) AS speed
          FROM {sample} WHERE isfinite(pm_e) AND isfinite(pm_n)
        ) SELECT mode,magnitude,count(*) AS total,
             count(*) FILTER (WHERE speed>=50),count(*) FILTER (WHERE speed>=100),count(*) FILTER (WHERE speed>=300),count(*) FILTER (WHERE speed>=1000),
             count(*) FILTER (WHERE speed>2000) FROM measured GROUP BY ALL ORDER BY mode,magnitude
    """).fetchall()
    return [dict(mode=mode, magnitude=magnitude, finite=n, **{
        tag: binomial(k,n) for tag,k in zip(("ge50","ge100","ge300","ge1000","gt2000"),counts)
    }) for mode,magnitude,n,*counts in rows]


def run(base):
    science = base / "v2.8/adoption/science"
    parent = base / "v2.7/main-production/closure"
    amendment = science.parent / "amendments.duckdb"
    receipt = read_summary(science/"readback.json")
    staged = read_summary(science.parent/"staged.json")
    if receipt["staged"] != digest(science.parent/"staged.json") or staged["amendment_database"] != digest(amendment):
        raise ValueError("Stationary controls require the adopted scientific readback")
    with duckdb.connect() as db:
        db.execute("SET threads=12")
        db.execute("SET memory_limit='26GB'")
        db.execute("SET temp_directory=?",[os.environ["TMPDIR"]])
        db.execute(f"ATTACH {literal(amendment)} AS changed (READ_ONLY)")
        same = receipt.get("all_scientific_rows_identical",False)
        spec = parent/"private_spectra.parquet" if same else science/"private_spectra.parquet"
        db.read_parquet(str(spec)).create_view("qso")
        files = [str(parent/"science-readback"/f"{i}.parquet") for i in range(32)]
        # These partitions were all verified against their receipts by motion_science_v28.
        db.read_parquet(files).create_view("old_science")
        db.execute("""CREATE TEMP VIEW galaxy AS
            SELECT o.mode,o.r,o.pm_e,o.pm_n FROM old_science o
            ANTI JOIN changed.aliases a ON a.previous_id=o.physical_id
            WHERE o.holdout_reference AND NOT o.reference_used AND o.reference_count=1
            UNION ALL SELECT mode,r,pm_e,pm_n FROM changed.additions
            WHERE holdout_reference AND NOT reference_used AND reference_count=1""")
        q = speed_counts(db,"qso")
        g = speed_counts(db,"galaxy")
    source = read_summary(base / receipt["stats_source"]) if same else receipt
    if sum(row["finite"] for row in g) != source["galaxy_total"]:
        raise ValueError("Held-galaxy denominators disagree")
    save_json(science/"stationary_motion.json",dict(readback=digest(science/"readback.json"),
        qso=q, held_galaxies=g, thresholds_mas_yr=[50,100,300,1000,2000],
        scope="All finite matched spectra and single-identity held galaxies; rates measure apparent high motions. They combine noisy ground fits, blends and association errors, and do not identify the fraction of misassociated moving stars. Intervals are conditional object-count Wilson intervals."))


if __name__ == "__main__":
    if not os.environ.get("SLURM_JOB_ID"):
        raise SystemExit("Use NERSC Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
