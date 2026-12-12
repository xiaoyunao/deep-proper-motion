"""Measure prospective amendments with frozen competition and held-year rules."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import os

import duckdb
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from .io import digest,read_summary,save_json
from .motion_refit_v28 import assess
from .production_targets_v27 import context,SCHEMA
from .unified_selection_v27 import sdss_rows


def run_bucket(task):
    b,stage,i,parts,policy,archive,seal=task
    output=stage/"refits"
    output.mkdir(exist_ok=True)
    basename="%04d-of-%04d"%(i,parts)
    output_rows=output/(basename+".parquet")
    evidence=output/(basename+".evidence.parquet")
    marker=output/(basename+".json")
    if marker.exists():
        r=read_summary(marker)
        if r["input"]!=seal or r["output"]!=digest(output_rows) or r["evidence"]!=digest(evidence):
            raise ValueError("Changed refit dependencies")
        return r["trials"]
    core=context(b)
    partition=stage/"fit-inputs/manifest.json"
    if partition.is_file():
        manifest=read_summary(partition)
        if manifest["binding"]["parts"]!=parts:
            raise ValueError("Wrong source partition scheme")
        where=stage/"fit-inputs"
        shards=[where/k for k,v in manifest["files"].items() if Path(k).parent.name=="bucket=%d"%i]
        for p in shards:
            if digest(p)!=manifest["files"][str(p.relative_to(where))]:
                raise ValueError("Changed partition input")
        data=(pd.concat([pq.ParquetFile(p).read().to_pandas() for p in shards],ignore_index=True) if shards else
              pd.DataFrame(columns=["survey","detection_id","seed","trial"]))
    else:
        conn=duckdb.connect(str(stage/"evidence.duckdb"),read_only=True)
        conn.execute("SET threads=1")
        conn.execute("SET memory_limit='5GB'")
        data=conn.execute("""WITH selected AS (
            SELECT seed,trial FROM trajectory_inventory WHERE hash(seed)%?=? AND years>=3 AND surveys>=2
            AND (trial<>'actual' OR route='gaia_holdout' OR prior_sources<>1 OR unowned>0 OR visits<>prior_size))
            SELECT e.*,o.physical_id AS previous_id,o.size AS previous_members FROM edges e
            SEMI JOIN selected s USING(seed,trial) LEFT JOIN owners o ON o.id=e.detection_id
            ORDER BY seed,trial,chi2_pred,detection_id""",[parts,i]).fetchdf()
        conn.close()
    archive=Path(archive)
    # Read each field's published native flag words once per bucket.
    labels=data.loc[data.survey.eq("SDSS"),"detection_id"].drop_duplicates()
    early=sdss_rows(labels,archive)
    outcomes=[]; amendments=[]
    for _,visits in data.groupby(["seed","trial"],sort=False):
        evidence_row,solution=assess(b,visits,early,core,policy,seal)
        outcomes.append(evidence_row)
        if solution is not None:
            amendments.append(solution)
    pq.write_table(pa.Table.from_pylist(amendments,schema=SCHEMA),output_rows.with_suffix(".part"),compression="zstd")
    output_rows.with_suffix(".part").replace(output_rows)
    # Fixed outcome schema also preserves unsupported bins in empty partitions.
    names=["seed","route","trial","visits","origins","prior_count","median_pred","mag","span","years",
           "held_year","held_n","held_chi2_max","speed","significance","physical_id","outcome"]
    pd.DataFrame.from_records(outcomes,columns=names).to_parquet(evidence,index=False,compression="zstd")
    save_json(marker,dict(input=seal,output=digest(output_rows),evidence=digest(evidence),trials=len(outcomes),eligible=len(amendments)))
    return len(outcomes)


if __name__=="__main__":
    from hashlib import sha256
    if not os.environ.get("SLURM_JOB_ID"):
        raise SystemExit("Use NERSC Slurm")
    p=argparse.ArgumentParser()
    p.add_argument("archive")
    p.add_argument("--pilot",action="store_true")
    p.add_argument("--workers",type=int,default=8)
    p.add_argument("--parts",type=int,default=64)
    p.add_argument("--part",type=int,default=0)
    p.add_argument("--jobs",type=int,default=1)
    a=p.parse_args()
    b=Path(os.environ["PSCRATCH"])/"deep-proper-motion"
    stage=b/"v2.8"/("motion-evidence-pilot" if a.pilot else "motion-evidence")
    policy=digest(Path(__file__).parents[2]/"configs/target_selection_v27.toml")
    seed=":".join(digest(q) for q in (stage/"evidence_summary.json",Path(__file__),Path(__file__).with_name("motion_refit_v28.py")))
    split=stage/"fit-inputs/manifest.json"
    if not a.pilot and not split.is_file(): raise ValueError("Full refit requires signed spatial partitions")
    seal=sha256((seed+(digest(split) if split.is_file() else "")).encode()).hexdigest()
    context(b)
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        for i,n in enumerate(pool.map(run_bucket,[(b,stage,i,a.parts,policy,a.archive,seal) for i in range(a.part,a.parts,a.jobs)])):
            if i%16==0: print("Fitted bucket",i,"hypotheses",n,flush=True)

