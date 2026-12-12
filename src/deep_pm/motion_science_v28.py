"""Read one staged catalogue on the same QSO, stellar and reference control definitions."""
from pathlib import Path
import os
from time import monotonic
import duckdb
import numpy as np
import pandas as pd

from . import production_science_v27 as original
from .alias_closure_v25 import literal
from .io import digest,read_summary,save_json
from .motion_master_v28 import open_master


def run(base,workers):
    w=base/"v2.8/adoption"
    staged=read_summary(w/"staged.json")
    old=base/"v2.7/main-production/closure"
    parent=read_summary(old/"receipt.json")
    entries=read_summary(base/"v2.4/joint/registration/private_full_coordinate_plan.json")["cores"]
    check=read_summary(w/"assessment.json")
    paths=[old/"science-readback"/("%d.parquet"%i) for i in range(32)]
    # These are exactly the original direct master projections, whose build
    # checked the adopted rows against the original closure. Reuse all 32.
    for f in paths:
        if digest(f)!=read_summary(f.with_suffix(".json"))["sha256"]:
            raise ValueError("Changed signed parent readback partition")
    out=w/"science"
    out.mkdir(exist_ok=True)
    if not check["adopted"]:
        prior=base/"v2.7/public/v27_production_science_complete_summary.json"
        if read_summary(prior)["closure"]!=digest(old/"receipt.json") or check["replaced"]:
            raise ValueError("An unchanged-readout shortcut needs identical parent members")
        save_json(out/"readback.json",dict(staged=digest(w/"staged.json"),original_science=digest(prior),
            stats_source=str(prior.relative_to(base)),counts=parent["summary"],all_scientific_rows_identical=True))
        return
    db=open_master(base,staged=True)
    db.execute("SET threads=32")
    db.execute("SET memory_limit='170GB'")
    db.execute("SET temp_directory=?",[os.environ["TMPDIR"]])
    db.read_parquet([str(p) for p in paths]).create_view("original_science")
    projection=original.science_projection("changed.additions")
    db.execute("""CREATE TEMP VIEW science_master AS SELECT o.* FROM original_science o
         ANTI JOIN changed.aliases a ON a.previous_id=o.physical_id UNION ALL BY NAME """+projection)
    counts=db.sql("""SELECT status,mode,r IS NULL AS unknown_r,count(*) n FROM science_master GROUP BY ALL""").fetchdf()
    expected=parent["summary"]["master"]+check["adopted"]-check["replaced"]
    if int(counts.n.sum())!=expected:
        raise ValueError("Before/after source identities fail to close")
    start=monotonic()
    spec=original.spectra(db,base,workers)
    qso=dict(known_r=int(spec.r.notna().sum()),unknown_r=int(spec.r.isna().sum()),
              strata=original.conditions(spec),spatial=original.map_stats(spec,5637434),strict_three=original.strict_qso(spec))
    galaxies=db.sql("""SELECT ra_deg AS ra,dec_deg AS dec,pm_e,pm_n,se_e,se_n,dominant_group,'all' AS bin
       FROM science_master WHERE holdout_reference AND NOT reference_used AND reference_count=1 AND pm_e IS NOT NULL""").fetchdf()
    quantiles=[f"approx_quantile({t}_{i},.5) AS {t}_{i}" for i in (1,2) for t in original.VARIANCE_TAGS]
    variance=db.sql(f"""SELECT mode,floor(r*2)/2 AS lower_r,count(*) AS n,{','.join(quantiles)}
                     FROM science_master WHERE pm_e IS NOT NULL GROUP BY ALL""").fetchdf()
    opportunities,stars=original.hlc_opportunities(base)
    eligible=opportunities[original.matcher.owns_spectrum(opportunities,entries)]
    folder,registered,gps_entries=original.gps_registration(base,entries)
    original.stellar_positions(db,stars if len(eligible) else stars.iloc[:0],gps_entries,"science_master")
    hlc=original.hcoords(db,stars,eligible)
    gps=original.gpscoords(db,base,folder,registered,gps_entries)
    for label,f in (("spectra",spec),("HLC",hlc),("GPS1+",gps)):
        f.drop(columns=["bin"],errors="ignore").to_parquet(out/("private_"+label+".parquet"),index=False)
    time_map=db.sql("""SELECT floor(ra_deg)::INT a,floor(dec_deg)::INT d,count(*) n,approx_quantile(span_years,.5) AS span
                      FROM science_master WHERE pm_e IS NOT NULL AND span_years IS NOT NULL GROUP BY 1,2 HAVING count(*)>=30 ORDER BY 1,2""").fetchall()
    mag_edges=np.arange(20.,23.51,.05)
    pm_edges=np.arange(-40.,40.1,1.)
    for axis in ("e","n"):
        f=spec.loc[np.isfinite(spec.r+spec["pm_"+axis])]
        qso[axis+"_density"]=original.density(f,"r","pm_"+axis,mag_edges,pm_edges)
    qso.update(r_edges=mag_edges,pm_edges=pm_edges)
    save_json(out/"readback.json",dict(staged=digest(w/"staged.json"),master_rows=expected,
              counts=counts.to_dict("records"),elapsed_seconds=monotonic()-start,qso=qso,
              galaxy_total=len(galaxies),held_galaxy=original.map_stats(galaxies,5637435),
              hlc=original.stellar_stats(hlc,"r"),gps=original.stellar_stats(gps,"rmag"),
              stellar_density={"HLC":original.stellar_density(hlc,"r"),"GPS1+":original.stellar_density(gps,"rmag")},
              time_map=time_map,variance=variance.astype(object).where(variance.notna(),None).to_dict("records")))
    db.close()


if __name__=="__main__":
    if not os.environ.get("SLURM_JOB_ID"): raise SystemExit("Use NERSC Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",24)

