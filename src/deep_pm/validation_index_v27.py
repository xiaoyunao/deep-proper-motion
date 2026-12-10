"""Freeze independent external validation identities before model comparison."""
import os
from pathlib import Path
import pandas as pd
from .color_trial_v26 import registration
from .io import digest,save_json
from .paired_reference_v27 import hashed,test_fold
from .reference_visits_v26 import read
from .robust_transfer_v27 import target_index


def run(base):
    root=base/"v2.4/joint"
    records=read(root/"registration/private_full_coordinate_plan.json")["cores"]
    old={e["core"] for e in registration(records)}
    extra=sorted((e["core"] for e in records if e["core"] not in old and test_fold(e["core"])==0),key=hashed)[:128]
    names=sorted(old|set(extra))
    pairs=target_index(base,names)
    pairs["held_origin"]=pairs.core.isin(extra)
    pairs["mag_bin"]=pairs.mag.astype(int)
    out=base/"v2.7/validation"
    out.mkdir(exist_ok=True)
    path=out/"fixed_pairs.parquet"
    pairs.to_parquet(path,index=False)
    save_json(base/"v2.7/public/v27_independent_validation_registration_summary.json",
              dict(file=digest(path),original_sources=len(old),external_sources=len(extra),
                   counts=pairs.groupby(["sample","mag_bin","held_origin"]).size().reset_index(name="count").to_dict("records"),
                   scope="Unique source slot per validation catalogue, excluding C0 training-member overlaps. Each published catalogue retains its own denominator."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use NERSC Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
