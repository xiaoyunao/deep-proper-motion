"""Sign a single entry point after identity, reference provenance and external readback."""
from pathlib import Path
import os
import numpy as np
from .io import read_summary,digest,save_json
from .motion_master_v28 import open_master


def run(b):
    w=b/"v2.8"
    out=w/"adoption"
    manifest=read_summary(out/"staged.json")
    evidence=read_summary(out/"assessment.json")
    validation=read_summary(out/"science/readback.json")
    held=read_summary(out/"science/held_motion.json")
    lineage=read_summary(w/"motion-lineage/summary.json")
    dcr=read_summary(w/"dcr-registered/registered_endpoint.json")
    mag=read_summary(w/"residuals/magnitude_direction.json")
    storage=read_summary(w/"dcr-registered/private_restored_capsules.json")
    footprint=read_summary(w/"motion-evidence/evidence_summary.json")
    if footprint["origins"]!=18110 or dcr["origins"]!=787 or dcr["passes_pm"] or mag["physical_direction_supported"]:
        raise ValueError("Calibration/scientific scope differs from stage registration")
    if validation["staged"]!=digest(out/"staged.json") or manifest["assessment"]!=digest(out/"assessment.json"):
        raise ValueError("Stale scientific readback")
    if len(storage)!=577 or any(r["state"] not in ("restored","original") for r in storage):
        raise ValueError("Unreconciled protected historical input")
    traced=read_summary(out/"science/archive_and_seasons.json")
    if traced["staged"]!=digest(out/"staged.json") or sum(r["n"] for r in traced["archive"])!=lineage["candidates"]:
        raise ValueError("Final archived membership is unaccounted for")
    if lineage["candidates"]<564 or held["parent"]<held["supported"]:
        raise ValueError("Invalid independent validation denominator")
    with open_master(b,staged=True) as db:
        db.execute("SET threads=24")
        db.execute("SET memory_limit='85GB'")
        db.execute("SET temp_directory=?",[os.environ["TMPDIR"]])
        if db.sql("SELECT count(*) FROM changed.additions").fetchone()[0]!=evidence["adopted"]:
            raise ValueError("Wrong additions at master entry")
        if db.sql("SELECT count(*) FROM changed.aliases").fetchone()[0]!=evidence["replaced"]:
            raise ValueError("Wrong replaced identities at master entry")
        # Verify actual through-entry counts and physical state only for changed keys.
        old=read_summary(b/"v2.7/main-production/closure/receipt.json")["summary"]["master"]
        total=old+evidence["adopted"]-evidence["replaced"]
        if not validation.get("all_scientific_rows_identical") and total!=validation["master_rows"]:
            raise ValueError("Main source counts do not match science denominator")
        ids=db.sql("FROM changed.additions SELECT physical_id ORDER BY physical_id LIMIT 16").fetchall()
        if ids:
            db.execute("CREATE TEMP TABLE probe(id VARCHAR PRIMARY KEY)")
            db.executemany("INSERT INTO probe VALUES (?)",ids)
            rows=db.sql("""SELECT m.physical_id,m.cov4,m.pmra,m.pmdec FROM master m SEMI JOIN probe ON probe.id=m.physical_id""").fetchall()
            if len(rows)!=len(ids) or len(set(x[0] for x in rows))!=len(ids):
                raise ValueError("New main entry does not return a unique source")
            for _,cov,e,n in rows:
                c=np.array(cov).reshape(4,4)
                if not np.isfinite(e+n) or not np.allclose(c,c.T) or np.linalg.eigvalsh(c).min()<=0:
                    raise ValueError("Invalid state behind staged entry")
        else:
            if db.sql("DESCRIBE master").fetchdf().column_name.tolist().count("pmra")!=1:
                raise ValueError("Missing ICRS fields")
    links=[out/"assessment.json",out/"science/archive_and_seasons.json",out/"science/readback.json",out/"science/held_motion.json",
           w/"motion-lineage/summary.json",w/"residuals/magnitude_direction.json",w/"dcr-registered/registered_endpoint.json",
           w/"motion-evidence/evidence_summary.json",w/"dcr-registered/private_restored_capsules.json"]
    save_json(out/"release.json",dict(manifest,master_rows=total,science_digests={str(p.relative_to(b)):digest(p) for p in links},
        adopted_calibration="quality-repaired C0",query="deep_pm.motion_master_v28.open_master",version="v2.8"))
    print("Released",total,"unique main rows;",evidence["adopted"],"motion updates",flush=True)


if __name__=="__main__":
    if not os.environ.get("SLURM_JOB_ID"): raise SystemExit("Use NERSC Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
