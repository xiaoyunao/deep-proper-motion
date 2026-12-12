"""Recover misplaced signed fits; audit live capsule bytes against their own receipts."""
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import shutil

from pyarrow.parquet import ParquetFile

from .io import digest, read_summary, save_json


def check(args):
    base, core, historical = args
    work = base / "v2.8/dcr-registered"
    marker = historical or work / "fits" / (core + ".json")
    receipt = read_summary(marker)
    target = work / "fits" / (core + ".parquet")
    report = dict(core=core, rows=receipt["rows"], original_receipt=historical is not None, capsules={})
    if not receipt["rows"]:
        report["fit"] = "zero"
        return report
    if target.is_file() and digest(target) == receipt["sha256"]:
        report["fit"] = "present"
        if historical is not None:
            return report
    for kind in ("incremental", "boundary"):
        capsule = base / "v2.6" / kind / target.name
        expected = read_summary(capsule.with_suffix(".json"))["sha256"]
        actual = digest(capsule)
        if expected == actual:
            report["capsules"][kind] = "original"
            continue
        if actual != receipt["sha256"]:
            report["capsules"][kind] = "unexplained_digest"
            continue
        report["capsules"][kind] = "equals_signed_fit"
        if ParquetFile(capsule).metadata.num_rows != receipt["rows"]:
            raise ValueError("Signed row mismatch")
        if not target.is_file():
            temp = target.with_suffix(".rescue")
            shutil.copyfile(capsule,temp)
            if digest(temp) != actual:
                raise IOError("Incomplete preservation copy")
            # Atomic replacement of a dangling link affects only the new directory.
            temp.replace(target)
        if digest(target) != actual:
            raise ValueError("Conflicting preserved fit")
        new_marker = target.with_suffix(".json")
        if not new_marker.exists():
            save_json(new_marker, receipt)
        report["fit"] = "recovered_exact"
    report.setdefault("fit","requires_replay")
    return report


if __name__ == "__main__":
    if not os.environ.get("SLURM_JOB_ID"):
        raise SystemExit("Use NERSC Slurm")
    base = Path(os.environ["PSCRATCH"]) / "deep-proper-motion"
    old = base / "v2.7/main-production/dcr/fits"
    work = base / "v2.8/dcr-registered"
    # A dangling v2.8 fit receipt may still point to a valid old receipt.
    names = {p.stem for f in (old,work/"fits") for p in f.glob("*.json")}
    tasks = [(base,n,old/(n+".json") if (old/(n+".json")).is_file() else None) for n in sorted(names)]
    with ThreadPoolExecutor(max_workers=12) as pool:
        records = list(pool.map(check,tasks))
    from collections import Counter
    save_json(work/"private_capsule_audit.json",records)
    for key in (True,False):
        rows=[r for r in records if r["original_receipt"] == key]
        print("Historical:",key,"fits:",dict(Counter(r["fit"] for r in rows)),
              "capsules:",dict(Counter((k+":"+v) for r in rows for k,v in r["capsules"].items())),flush=True)

