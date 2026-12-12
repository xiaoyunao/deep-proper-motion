"""Restore exact legacy input bytes where the misplaced fit was independently preserved."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import os

from .io import read_summary, digest, save_json
from .production_archive_restore_v27 import restore_increment


def repair(task):
    base, core, index, kind = task
    src=base/"v2.6"/kind/(core+".parquet")
    expected=read_summary(src.with_suffix(".json"))["sha256"]
    current=digest(src)
    if current == expected:
        return dict(core=core, kind=kind, state="original")
    private=base/"v2.8/dcr-registered/fits"/src.name
    if not private.is_file() or current!=digest(private) or current!=read_summary(private.with_suffix(".json"))["sha256"]:
        raise ValueError("A misplaced result must be preserved and signed before restoring its former input")
    if kind!="incremental":
        return dict(core=core, kind=kind, state="boundary_requires_original")
    recovered=restore_increment(base,src,expected,index)
    # Atomic replacement confined to already identified misplaced output files.
    # Preserve the old bytes in the independently verified DCR output path.
    temp=src.with_suffix(".restoring-v28")
    if temp.exists():
        if digest(temp)!=expected:
            raise ValueError("Unexpected restoration staging contents")
    else:
        os.link(recovered,temp)
    if digest(temp)!=expected or digest(src)!=current:
        raise ValueError("Concurrent change to legacy input")
    temp.replace(src)
    if digest(src)!=expected:
        raise ValueError("Original SHA not restored")
    return dict(core=core,kind=kind,state="restored",expected=expected,displaced=current)


if __name__=="__main__":
    if not os.environ.get("SLURM_JOB_ID"):
        raise SystemExit("Use NERSC Slurm")
    b=Path(os.environ["PSCRATCH"])/"deep-proper-motion"
    w=b/"v2.8/dcr-registered"
    rows=read_summary(w/"private_capsule_audit.json")
    cores=read_summary(b/"v2.4/joint/registration/private_full_coordinate_plan.json")["cores"]
    index={v["core"]:i for i,v in enumerate(cores)}
    tasks=[(b,r["core"],index[r["core"]],k) for r in rows for k,state in r["capsules"].items() if state=="equals_signed_fit"]
    with ProcessPoolExecutor(max_workers=16) as pool:
        results=list(pool.map(repair,tasks,chunksize=1))
    save_json(w/"private_restored_capsules.json",results)
    from collections import Counter
    print("Original capsule verification:",dict(Counter(i["state"] for i in results)),flush=True)

