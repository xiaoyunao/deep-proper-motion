"""Persist signed pre-morphology NSC alias shards; aliases are not final identities."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path
from time import monotonic

import numpy as np
import pandas as pd

from .continuous_reference import verify_directory
from .exposure_catalogues import inside
from .io import digest, save_json
from .paper_readout_v25 import BASELINE, CLOSURE


def core(task):
    entry, output = task
    label = entry["core"]
    source = Path(entry["source"])
    signed = digest(source/"run_manifest.json")
    if signed != entry["source_receipt_sha256"]:
        raise ValueError("Changed input registration")
    directory = output/"aliases"/label
    directory.mkdir(parents=True, exist_ok=True)
    proof = directory/"receipt.json"
    table = directory/"private_nsc_aliases.parquet"
    binding = dict(registration=signed, implementation=digest(Path(__file__)))
    if proof.exists():
        receipt = json.loads(proof.read_text())
        if receipt["binding"] != binding or receipt["sha256"] != digest(table):
            raise ValueError("Changed signed alias shard")
        return receipt
    begin = monotonic()
    verify_directory(source, ("official_nsc.csv",))
    types = dict(id=str, ra=float, dec=float, pmra=float, pmdec=float, pmraerr=float,
                 pmdecerr=float, deltamjd=float, ndet=float)
    alias = pd.read_csv(source/"official_nsc.csv", usecols=list(types), dtype=types)
    if alias.id.isna().any() or alias.id.duplicated().any():
        raise ValueError("Missing or repeated archive identity within a signed table")
    valid_position = np.isfinite(alias.ra) & np.isfinite(alias.dec) & alias.dec.between(-90.,90.)
    valid = alias.loc[valid_position].copy()
    valid["in_core"] = inside(valid.ra.to_numpy(),valid.dec.to_numpy(),entry["spec"])
    stats = valid[["pmra", "pmdec", "pmraerr", "pmdecerr", "deltamjd"]].to_numpy()
    valid["official_has_finite_pm"] = (np.isfinite(stats).all(axis=1)
                                       & (abs(stats[:,:2]) < 1e5).all(axis=1)
                                       & (stats[:,2:] > 0).all(axis=1))
    draft=table.with_suffix(".tmp")
    valid.to_parquet(draft,index=False,compression="zstd")
    draft.replace(table)
    in_core=valid.loc[valid.in_core]
    receipt=dict(binding=binding, sha256=digest(table), archive_rows=len(alias),
                 invalid_positions=int((~valid_position).sum()), nominal_objects=len(in_core),
                 nominal_finite_published_nsc=int(in_core.official_has_finite_pm.sum()),
                 source_bytes=(source/"official_nsc.csv").stat().st_size, seconds=monotonic()-begin)
    save_json(proof,receipt)
    return receipt


def run(base, output, workers, start, stop, pilot):
    root=base/"joint"
    closure=root/"catalogue/v22_catalogue_ownership_summary.json"
    if digest(closure)!=CLOSURE:
        raise ValueError("Wrong v2.4 closure")
    plan=root/"registration/private_full_coordinate_plan.json"
    binding=json.loads((root/"catalogue/private_closure_binding.json").read_text())
    signature=digest(plan)
    if binding["plan_sha256"] != signature:
        raise ValueError("Alias registry differs from source closure")
    entries=json.loads(plan.read_text())["cores"]
    if pilot:
        indices=np.linspace(0,len(entries)-1,96,dtype=int)
        selection=[entries[i] for i in indices]
        name="pilot96"
    else:
        if not 0<=start<stop<=len(entries):
            raise ValueError("Use a complete registered interval")
        selection=entries[start:stop]
        name=f"{start}-{stop}"
    begin=monotonic()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        records=list(pool.map(core,[(entry,output) for entry in selection],chunksize=4))
    totals={key:sum(x[key] for x in records) for key in
            ("archive_rows","invalid_positions","nominal_objects","nominal_finite_published_nsc","source_bytes")}
    save_json(output/"public"/f"v25_nsc_alias_{name}_summary.json",dict(baseline=BASELINE,
              closure_sha256=CLOSURE, registration_sha256=signature, cores=len(records), mode=name,
              **totals, worker_seconds=sum(x["seconds"] for x in records), elapsed_seconds=monotonic()-begin,
              slurm_job=os.environ["SLURM_JOB_ID"],
              scope="Published NSC object alias records from signed caches, before morphology. Archive rows include halo copies. Nominal counts use published positions in disjoint owner rectangles, before native geometry and linkage to blind and Xiao/SDSS identities."))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("base",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--workers",type=int,default=8)
    p.add_argument("--start",type=int,default=0)
    p.add_argument("--stop",type=int,default=0)
    p.add_argument("--pilot",action="store_true")
    a=p.parse_args()
    if not os.getenv("SLURM_JOB_ID") or not 1<=a.workers<=int(os.environ["SLURM_CPUS_PER_TASK"]):
        p.error("Use assigned CPUs on Slurm")
    run(a.base,a.output,a.workers,a.start,a.stop,a.pilot)
