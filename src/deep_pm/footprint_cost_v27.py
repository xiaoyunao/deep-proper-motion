"""Audit the physical size of changed reference components and actual pilot throughput."""
import os
from pathlib import Path
import numpy as np
import pandas as pd
from .full_coordinate_catalogue import member_key
from .io import digest,save_json
from .mother_catalogue_v26 import open_mother
from .reference_visits_v26 import read


def run(base):
    work=base/"v2.7"
    sample=read(work/"public/v27_full_core_cost_summary.json")
    proofs={r["output"] for r in sample["records"]}
    records=[]
    for file in sorted((work/"full_core_trial").glob("*.parquet")):
        if digest(file) not in proofs:
            raise ValueError("Unsigned full-core output")
        df=pd.read_parquet(file)
        if len(df) and ((df.ids.map(member_key)!=df.member_sha).any() or df.member_sha.duplicated().any()):
            raise ValueError("Member digest or uniqueness mismatch")
        selected=df.select_mag.notna()
        if not (df.select_mag[selected]<23.5).all() or not df.loc[~selected,"magnitude_source"].eq("unknown").all():
            raise ValueError("Source magnitude does not follow frozen selection")
        finite=df.pm.notna()
        cv=np.stack(df.cov4[finite]).reshape(-1,4,4) if finite.any() else np.zeros((0,4,4))
        if not np.isfinite(cv).all() or (np.linalg.eigvalsh(cv)<=0).any():
            raise ValueError("Invalid archived 4x4 covariance")
        records.append(df.loc[finite,["member_sha","pm","mode","select_mag"]])
    trial=pd.concat(records,ignore_index=True).drop_duplicates("member_sha")
    with open_mother(base) as db:
        db.execute("SET threads=12")
        db.execute("SET memory_limit='65GB'")
        db.register("trial",trial)
        same=db.sql("""SELECT t.member_sha,t.pm,ground.pm_e,ground.pm_n,t.mode
                       FROM ground JOIN trial t ON t.member_sha=physical_id""").fetchdf()
        totals=db.sql("SELECT graph,mode,count(*) n FROM ground GROUP BY ALL").fetchdf()
    if same.member_sha.duplicated().any() or totals.n.sum()!=492746434:
        raise ValueError("Unclosed v2.6 identities or ground count")
    diff=np.stack(same.pm)-same[["pm_e","pm_n"]].to_numpy() if len(same) else np.empty((0,2))
    data=sample["records"]
    src=sum(r["rows"] for r in data)
    bytes_out=sum(r["output_bytes"] for r in data)
    save_json(work/"public/v27_replay_cost_and_parity_summary.json",dict(records=len(trial),same_members=len(same),
        max_equal_member_pm_difference=np.max(abs(diff),axis=0) if len(diff) else None,
        median_equal_member_pm_difference=np.median(abs(diff),axis=0) if len(diff) else None,
        rows=src,finite=sum(r["finite"] for r in data),total_cpu_seconds=sum(r["cpu_seconds"] for r in data),
        compressed_trial_bytes_per_record=bytes_out/src,known_ground_states=totals.to_dict("records"),
        scope="Full-core source policy pilot on unchanged C0; equal physical-member verification and cost measurements. No chromatic or quality-adjusted source count extrapolation."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use NERSC Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
