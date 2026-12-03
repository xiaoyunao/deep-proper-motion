"""Index signed v2.4 origin ranges before global member and ownership closure."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import fcntl
from hashlib import sha256
import json
import os
from pathlib import Path

from deep_pm.full_coordinate_catalogue import index_core
from deep_pm.io import digest, save_json


def run(root, output, ranges, workers, ready_only=False):
    reg = root / "registration/private_full_coordinate_plan.json"
    plan = json.loads(reg.read_text())
    path = root / "admission/v24_reference_admission_summary.json"
    admission = json.loads(path.read_text())
    if not plan.get("production_blind") or admission["graph_registration_sha256"] != digest(reg):
        raise ValueError("Changed production registration")
    cores = plan["cores"]
    selected = []
    for lo, hi in ranges:
        if lo % 192 or not 0 <= lo < hi <= len(cores) or (hi != len(cores) and hi % 192):
            raise ValueError("Use complete registered scheduling ranges")
        selected.extend(range(lo, hi, 192))
    if len(selected) != len(set(selected)):
        raise ValueError("Overlapping index request")
    summaries = []
    busy = []
    for lo in sorted(selected):
        hi = min(lo + 192, len(cores))
        folder = root / "batch" / f"component-range-{lo}-{hi}"
        folder.mkdir(parents=True, exist_ok=True)
        with (folder / "private_early_index.lock").open("a") as lock:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                if not ready_only:
                    raise
                busy.append(lo)
                continue
            if (root / "catalogue/v22_catalogue_ownership_summary.json").is_file():
                raise ValueError("Ownership already closed")
            tasks, hashes = [], []
            for i in range(lo, hi):
                entry = cores[i]
                name = entry["core"]
                receipt = root / "sources" / name / "v22_source_core_summary.json"
                if ready_only:
                    indexed = root / "catalogue/index" / name / "private_index_receipt.json"
                    if indexed.is_file() or not receipt.is_file():
                        continue
                proof = json.loads(receipt.read_text())
                ticket = proof["ticket"]
                if (proof["core"] != name or ticket["spectral_evaluation"] != "after-global-closure"
                        or any(admission["graphs"].get(k) != v for k, v in ticket["graphs"].items())):
                    raise ValueError("Different source, physical graph, or blind evaluation")
                hashes.append(digest(receipt))
                tasks.append((i, entry, str(root), {name: None}))
            if not tasks:
                continue
            counts = dict(origin_science=0, inside_union=0, transferred=0, exterior=0)
            with ProcessPoolExecutor(max_workers=workers) as pool:
                for source_sha, finished in zip(hashes, pool.map(index_core, tasks)):
                    if finished["ticket"]["source_summary_sha256"] != source_sha:
                        raise ValueError("Source changed during indexing")
                    for key in counts:
                        counts[key] += finished[key]
            if counts["inside_union"] + counts["exterior"] != counts["origin_science"]:
                raise ValueError("Origin counts do not close")
            summaries.append(dict(start=lo, stop=hi, checked=len(tasks),
                                  source_receipt_set_sha256=sha256("\n".join(hashes).encode()).hexdigest(),
                                  **counts))
    save_json(output, dict(ranges=summaries, signed_missing_only=ready_only, busy_range_starts=busy, registration_sha256=digest(reg),
                           reference_admission_sha256=digest(path), slurm_job=os.environ["SLURM_JOB_ID"],
                           scope="Canonical indexing of signed origins. Checked counts describe the actual indexed cohort. "
                                 "Index ownership remains preliminary until catalogue-wide detection conflicts close."))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--range", dest="ranges", nargs=2, type=int, action="append", required=True)
    p.add_argument("--workers", type=int, required=True)
    p.add_argument("--ready-only", action="store_true", help="Index only signed, not yet indexed origins and skip busy ranges.")
    a = p.parse_args()
    if not os.environ.get("SLURM_JOB_ID") or not 0 < a.workers <= int(os.environ["SLURM_CPUS_PER_TASK"]):
        p.error("Use assigned Slurm CPUs")
    run(a.root, a.output, a.ranges, a.workers, a.ready_only)
