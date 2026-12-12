"""Detection-level held DR3 recovery on the adopted ground catalogue."""
from pathlib import Path
import os
import duckdb
import numpy as np
import pandas as pd

from .alias_closure_v25 import literal
from .io import digest,read_summary,save_json
from .stripe82_comparison_v24 import binomial


def run(b):
    w=b/"v2.8"
    out=w/"adoption/science"
    out.mkdir(exist_ok=True)
    src=w/"gaia-opportunity/private_opportunities.parquet"
    scope=read_summary(w/"gaia-opportunity/summary.json")
    if digest(src)!=scope["sha"]:
        raise ValueError("Held DR3 denominator changed")
    cat=b/"v2.7/main-production/closure/master.duckdb"
    db=duckdb.connect()
    db.execute("SET threads=16")
    db.execute("SET memory_limit='75GB'")
    db.execute("SET temp_directory=?",[os.environ["TMPDIR"]])
    for tag,p in [("e",w/"motion-evidence/evidence.duckdb"),("old",cat),("new",w/"adoption/amendments.duckdb")]:
        db.execute(f"ATTACH {literal(p)} AS {tag} (READ_ONLY)")
    db.execute("""CREATE TEMP TABLE ground_hits AS SELECT seed,detection_id AS id,observation_time,survey,exposure_id
       FROM (SELECT *,lead(chi2_pred) OVER visits AS runner,row_number() OVER visits AS rank FROM e.edges
          WHERE trial='actual' AND route='gaia_holdout' WINDOW visits AS
          (PARTITION BY seed,survey,exposure_id ORDER BY chi2_pred,detection_id)) t
       WHERE rank=1 AND (runner IS NULL OR runner-chi2_pred>=9)""")
    db.execute("""CREATE TEMP TABLE truth AS SELECT * FROM read_parquet(?) WHERE mode='gaia_holdout'""",[str(src)])
    opp=db.sql("""SELECT t.physical_id,t.ra_deg,t.dec_deg,t.speed,t.phot_g_mean_mag,t.pm_e,t.pm_n,
       count(h.id) AS possible_hits,count(DISTINCT floor(2000+(h.observation_time-51544.5)/365.25)) AS years,
       count(DISTINCT h.survey) AS surveys,(max(h.observation_time)-min(h.observation_time))/365.25 AS span
       FROM truth t LEFT JOIN ground_hits h ON h.seed=t.physical_id GROUP BY ALL""").fetchdf()
    sky=read_summary(b/"v2.7/public/v27_production_science_complete_summary.json")["time_map"]
    density={(int(a),int(d)):n/(180/np.pi*(np.sin(np.deg2rad(d+1))-np.sin(np.deg2rad(d)))) for a,d,n,_ in sky}
    opp["density"]=[density.get((int(np.floor(a))%360,int(np.floor(d))),np.nan) for a,d in zip(opp.ra_deg,opp.dec_deg)]
    eligible=(opp.years>=3)&opp.surveys.eq(2)
    columns=b/"v2.7/main-production/closure/science-readback"
    files=[columns/("%d.parquet"%i) for i in range(32)]
    for part in files:
        if digest(part)!=read_summary(part.with_suffix(".json"))["sha256"]:
            raise ValueError("Changed ground validation source")
    db.read_parquet([str(p) for p in files]).create_view("all_ground_states")
    db.execute("""CREATE TEMP TABLE ground_states AS SELECT physical_id,pm_e,pm_n FROM all_ground_states
        SEMI JOIN (SELECT DISTINCT o.physical_id FROM e.owners o SEMI JOIN ground_hits h USING(id)) k USING(physical_id)""")
    results=[]
    all_matches=[]
    for stage in ("old","adopted"):
        membership=("o.physical_id" if stage=="old" else "coalesce(a.physical_id,o.physical_id)")
        extra="" if stage=="old" else "LEFT JOIN new.adopted_members a USING(id)"
        db.execute(f"""CREATE OR REPLACE TEMP TABLE fractions AS SELECT h.seed,
              {membership} AS ground_id,count(DISTINCT id) AS hits,count(DISTINCT h.survey) AS surveys,
              count(DISTINCT floor(2000+(h.observation_time-51544.5)/365.25)) AS years,
              any_value(o.key_id) AS old_key
              FROM ground_hits h LEFT JOIN e.owners o USING(id) {extra} GROUP BY 1,2""")
        # A physical majority must be unique. Compare the measured ground state
        # at that identity, never a precomputed Gaia–NSC object match.
        sql="""WITH best AS (SELECT *,lead(hits) OVER winners AS second,row_number() OVER winners AS rank
                 FROM fractions WHERE ground_id IS NOT NULL WINDOW winners AS (PARTITION BY seed ORDER BY hits DESC,ground_id))
               SELECT b.seed,b.ground_id,b.hits,b.surveys,b.years,b.second,
                 CASE WHEN n.physical_id IS NOT NULL THEN n.pm_e ELSE p.pm_e END AS measured_e,
                 CASE WHEN n.physical_id IS NOT NULL THEN n.pm_n ELSE p.pm_n END AS measured_n
               FROM best b LEFT JOIN ground_states p ON p.physical_id=b.ground_id
               LEFT JOIN new.rows n ON n.physical_id=b.ground_id WHERE b.rank=1"""
        if stage=="old":
            sql=sql.replace("CASE WHEN n.physical_id IS NOT NULL THEN n.pm_e ELSE p.pm_e END","p.pm_e").replace(
                "CASE WHEN n.physical_id IS NOT NULL THEN n.pm_n ELSE p.pm_n END","p.pm_n")
        match=db.sql(sql).fetchdf()
        f=opp.merge(match,left_on="physical_id",right_on="seed",how="left",suffixes=("","_found"),validate="one_to_one")
        f["opportunity"]=eligible.to_numpy()
        # Fixed, directly interpretable validation tolerance. Also save raw errors.
        f["pm_difference"]=np.hypot(f.pm_e-f.measured_e,f.pm_n-f.measured_n)
        f["recovered"]=f.opportunity & f.hits.ge(.8*f.possible_hits) & f.hits.gt(f.second.fillna(0)) & f.surveys_found.eq(2)&f.years_found.ge(3)&(f.pm_difference<=np.maximum(10.,.15*f.speed))
        f["stage"]=stage
        f["density_bin"]=pd.cut(f.density,[0,30000,60000,100000,np.inf],right=False)
        all_matches.append(f.copy())
        all_matches[-1]["density_bin"]=f["density_bin"].astype("string")
        f["speed_bin"]=pd.cut(f.speed,[50,100,300,1000,2000.0001],right=False)
        f["G_bin"]=pd.cut(f.phot_g_mean_mag,[-100,16,18,20],right=False)
        f["span_bin"]=pd.cut(f.span,[0,5,10,15,20,np.inf],right=False)
        for field in ("speed_bin","G_bin","span_bin","density_bin"):
            for label,k in f.groupby(field,observed=True):
                g=k.loc[k.opportunity]
                recovered=g.loc[g.recovered,"pm_difference"]
                results.append(dict(stage=stage,dimension=field,bin=str(label),parent=len(k),eligible=len(g),
                    recovery=binomial(int(g.recovered.sum()),len(g)),conditional_median_pm_difference=float(recovered.median()) if len(recovered) else None))
    pd.concat(all_matches,ignore_index=True).to_parquet(out/"private_held_dr3.parquet",index=False,compression="zstd")
    save_json(out/"held_motion.json",dict(parent=len(opp),supported=int(eligible.sum()),results=results,
              input_sha=digest(src),scope="Held G<20 DR3 references. Measured multiple-season ground visits define the conditional opportunity. At least 80% of unambiguous detections in one ground source, both surveys, three years, and PM vector within max(10 mas/yr,15% of truth speed). DR2 provides upstream WCS ancestry."))
    db.close()


if __name__=="__main__":
    if not os.environ.get("SLURM_JOB_ID"): raise SystemExit("Use NERSC Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")

