"""False-proposal sensitivity against every registered seed in each input stratum."""
import os
from pathlib import Path
import duckdb
import numpy as np
import pandas as pd
from .alias_closure_v25 import literal
from .io import digest,read_summary,save_json
from .stripe82_comparison_v24 import binomial


def run(b):
    w=b/"v2.8"
    resolved=w/"adoption"
    target=resolved/"science"
    target.mkdir(exist_ok=True)
    ground=w/"ground-seeds"
    cfg=read_summary(ground/"summary.json")
    paths=[ground/("%02d.parquet"%r["bucket"]) for r in cfg["partitions"]]
    seeds=pd.concat([pd.read_parquet(p,columns=["physical_id","r","speed","span_years","ra_deg","dec_deg"]) for p in paths],ignore_index=True)
    seeds["route"]="ground"
    gaia=w/"gaia-opportunity/private_opportunities.parquet"
    g=pd.read_parquet(gaia,columns=["physical_id","mode","phot_g_mean_mag","speed","ra_deg","dec_deg"])
    g=g.loc[g["mode"].eq("gaia_seed")].rename(columns={"phot_g_mean_mag":"r"})
    g["route"]="Gaia-assisted"
    f=pd.concat([seeds,g],ignore_index=True).rename(columns={"physical_id":"seed"})
    if f.seed.duplicated().any(): raise ValueError("Duplicated motion proposals")
    f["control"]=pd.util.hash_pandas_object(f.seed,index=False).to_numpy()%16==0
    sky=read_summary(b/"v2.7/public/v27_production_science_complete_summary.json")["time_map"]
    grid=np.full((360,180),np.nan)
    for a,d,n,_ in sky:
        area=np.rad2deg(1.)*(np.sin(np.deg2rad(d+1))-np.sin(np.deg2rad(d)))
        if -90<=d<90: grid[int(a)%360,int(d)+90]=n/area
    f["density"]=grid[np.floor(f.ra_deg).astype(int)%360,np.floor(f.dec_deg).astype(int).clip(-90,89)+90]
    f["speed_bin"]=pd.cut(f.speed,[50,100,300,1000,2000.0001],right=False)
    f["mag_bin"]=pd.cut(f.r,[-np.inf,18,20,21,22,23,23.5,np.inf],right=False)
    f["span_bin"]=pd.cut(f.span_years,[0,2,5,10,15,20,np.inf],right=False)
    f["density_bin"]=pd.cut(f.density,[0,30000,60000,100000,np.inf],right=False)
    db=duckdb.connect()
    db.execute("SET threads=12")
    db.execute("SET memory_limit='36GB'")
    db.execute("SET temp_directory=?",[os.environ["TMPDIR"]])
    for tag,path in (("am",resolved/"amendments.duckdb"),("ev",w/"motion-evidence/evidence.duckdb")):
        db.execute(f"ATTACH {literal(path)} AS {tag} (READ_ONLY)")
    paths=sorted((w/"motion-evidence/refits").glob("*.evidence.parquet"))
    if len(paths)!=512: raise ValueError("Incomplete refit registry")
    db.read_parquet([str(p) for p in paths],union_by_name=True).create_view("trials")
    statuses=db.sql("""SELECT trial,outcome,count(*) AS proposals FROM trials GROUP BY ALL ORDER BY trial,outcome""").fetchdf()
    admitted=db.sql("""SELECT DISTINCT t.seed FROM trials t JOIN am.rows r USING(physical_id)
                      WHERE t.trial='actual' AND t.outcome='eligible_for_global_competition'""").fetchdf()
    table=[]
    for trial in ("actual","shifted","incoherent"):
        if trial=="actual":
            pool=f.copy()
            passed=admitted.seed
        else:
            passed=db.execute("SELECT DISTINCT seed FROM trials WHERE trial=? AND outcome='control_pass'",[trial]).fetchdf().seed
            pool=f.loc[f.control].copy()
        pool["passed"]=pool.seed.isin(passed)
        for dim in ("speed_bin","mag_bin","span_bin","density_bin"):
            label=pool[dim].astype("string").fillna("unavailable")
            for (route,band),t in pool.groupby([pool.route,label],sort=False):
                table.append(dict(trial=trial,route=route,dimension=dim,bin=str(band),
                             rate=binomial(int(t.passed.sum()),len(t))))
    save_json(target/"control_rates.json",dict(staged=digest(resolved/"staged.json"),ground=len(seeds),assisted=len(g),
              strata=table,refit_dispositions=statuses.to_dict("records"),
              scope="All frozen proposals, including zero hits. Rates per ground or assisted seed, not confirmed stars; actual counts distinct proposals pointing to adopted membership. Randomized controls use the same 1/16 hash sample as search. Input r for ground, G for Gaia; input ground-tracklet time span only. Density of finite parent PM per square degree in supported cells."))
    db.close()


if __name__=="__main__":
    if not os.environ.get("SLURM_JOB_ID"): raise SystemExit("Use NERSC Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
