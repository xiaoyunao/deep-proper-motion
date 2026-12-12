"""Complete missing motion partitions after fixing indexing of rejected detections."""
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import os
from pathlib import Path
from tempfile import TemporaryDirectory

from . import motion_measure_v28 as measure
from . import motion_refit_v28 as refit
from .io import digest, read_summary, save_json


PREVIOUS = "88d1d056ee46123ad6fd746e43df4284cb33e3a7274a36c413e2cc6b581d7e8e"
CURRENT = "1bf31117b519e0e7250211f49942fc90860e5c1e5a58e177aa502ea7a9890d94"
MEASURE = "d28568f778b0022c78ae4bcc72066ba7c1bc545ceb4530dfc9c1a63d76beb457"


def run(base, archive, workers):
    stage = base/"v2.8/motion-evidence"
    if digest(Path(refit.__file__))!=CURRENT or digest(Path(measure.__file__))!=MEASURE:
        raise ValueError("Only the verified rejected-visit indexing repair is eligible for reuse")
    source = digest(stage/"evidence_summary.json")
    split = stage/"fit-inputs/manifest.json"
    split_hash = digest(split)
    def signature(kernel):
        return sha256((":".join([source,MEASURE,kernel])+split_hash).encode()).hexdigest()
    old, new = signature(PREVIOUS), signature(CURRENT)
    policy = digest(Path(__file__).parents[2]/"configs/target_selection_v27.toml")
    parts = read_summary(split)["binding"]["parts"]
    existing, missing = [], []
    def task(i, here=stage, key=new):
        return (base,here,i,parts,policy,archive,key)
    for i in range(parts):
        stem=f"{i:04d}-of-{parts:04d}"
        path=stage/"refits"/(stem+".json")
        if path.exists():
            record=read_summary(path)
            if record["input"] not in (old,new):
                raise ValueError("Unregistered partition dependency")
            # Already-completed path in run_bucket verifies both stored hashes.
            measure.run_bucket(task(i,key=record["input"]))
            existing.append((i,record))
        else:
            missing.append(i)
    check = next(i for i,r in existing if r["input"]==old and r["eligible"]>0)
    measure.context(base)
    with TemporaryDirectory(dir=stage,prefix="compatibility-") as folder:
        here=Path(folder)
        (here/"fit-inputs").symlink_to(split.parent,target_is_directory=True)
        measure.run_bucket(task(check,here,old))
        name=f"{check:04d}-of-{parts:04d}.json"
        if read_summary(here/"refits"/name)!=read_summary(stage/"refits"/name):
            raise ValueError("Physical membership, state, covariance or control outcome changed")
    with ProcessPoolExecutor(max_workers=min(workers,max(1,len(missing)))) as pool:
        for count in pool.map(measure.run_bucket,[task(i) for i in missing]):
            print("Recovered partition:",count,"hypotheses",flush=True)
    save_json(stage/"refit_recovery.json",dict(parts=parts,reused=len(existing),completed_missing=len(missing),
        equality_partition=check,equality_receipt_sha=digest(stage/"refits"/name),previous=old,updated=new,
        same_scientific_inputs="Rejected detections have no calibrated position in another reference component. All fitted, held and common-draw calculations use the same valid indices as before. Real comparison includes the full trial ledger and all amended source columns."))


if __name__=="__main__":
    from argparse import ArgumentParser
    if not os.environ.get("SLURM_JOB_ID"): raise SystemExit("Use NERSC Slurm")
    p=ArgumentParser()
    p.add_argument("archive",type=Path)
    p.add_argument("--workers",type=int,default=12)
    a=p.parse_args()
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",a.archive,a.workers)
