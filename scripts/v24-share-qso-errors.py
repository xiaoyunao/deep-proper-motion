"""Co-process the tail of the frozen QSO error queue using the same Slurm worker."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import os
from pathlib import Path

import pandas as pd

from deep_pm import footprint_public_errors_v24 as errors
from deep_pm.io import digest, save_json


def publish(task):
    root, destination, private, entry, chosen, pairing = task
    final = destination / (entry["core"] + ".json")
    source = root / "sources" / entry["core"] / "v22_source_core_summary.json"
    ticket = dict(pairing=pairing, source=digest(source), implementation=digest(Path(errors.__file__)))
    if final.exists():
        if errors.read(final)["ticket"] != ticket:
            raise ValueError("Different spectral or physical source version")
        return 0
    wanted = sorted(q for q, _ in chosen.values())
    path = Path(errors.one((root, private, entry, chosen, pairing)))
    result = errors.read(path)
    if result["ticket"] != ticket or sorted(q for q, _ in result["members"]) != wanted:
        raise ValueError("Physical response returned a different spectral population")
    try:
        # The direct worker owns the standard .part path. Only expose our
        # completed immutable file, even if both workers reach this core.
        os.link(path, final)
    except FileExistsError:
        if digest(path) != digest(final):
            raise ValueError("Two workers disagree on the same core")
    path.unlink()
    return 1


def run(root, workers):
    folder = root / "assessment/qso"
    proof = folder / "v24_spectral_pairing_summary.json"
    frame_file = folder / "private_final_spectral_pairing.parquet"
    binding = errors.read(proof)
    if (binding["closure_sha256"] != digest(root / "catalogue/v22_catalogue_ownership_summary.json")
            or binding["private_pair_sha256"] != digest(frame_file)):
        raise ValueError("Different final spectral sample")
    fields = ["q", "core", "slot", "reference_r"] + [
        method + "_pm_" + axis for method in ("ours", "xiao", "nsc") for axis in "en"
    ]
    frame = pd.read_parquet(frame_file, columns=fields).dropna(subset=fields)
    frame = frame.loc[frame.reference_r.ge(21) & frame.reference_r.lt(23)]
    plan = errors.read(root / "registration/private_full_coordinate_plan.json")
    entries = {entry["core"]: entry for entry in plan["cores"]}
    destination = folder / "physical-errors"
    private = folder / ("private-parallel-" + os.environ["SLURM_JOB_ID"])
    private.mkdir(exist_ok=True)
    pairing = digest(proof)
    tasks = []
    for core, group in frame.groupby("core", sort=True):
        chosen = {int(r.slot): (int(r.q), int(r.reference_r)) for r in group.itertuples()}
        if len(chosen) != len(group):
            raise ValueError("Repeated source slot in copied task")
        tasks.append((root, destination, private, entries[core], chosen, pairing))
    print("Strict faint cores and sources:", len(tasks), len(frame), flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        processed = sum(pool.map(publish, reversed(tasks), chunksize=1))
    save_json(private / "summary.json", dict(eligible_cores=len(tasks), independently_processed=processed,
             eligible_spectra=len(frame), pairing_sha256=pairing, implementation_sha256=digest(Path(errors.__file__))))
    print("Closed independently evaluated cores:", processed, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("--workers", type=int, required=True)
    a = p.parse_args()
    if not os.getenv("SLURM_JOB_ID") or not 1 <= a.workers <= int(os.environ["SLURM_CPUS_PER_TASK"]):
        p.error("Use assigned Slurm CPUs")
    run(a.root, a.workers)
