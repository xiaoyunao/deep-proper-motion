"""Run the frozen v2.4 source fitter with its verified isolated fork workers."""
import argparse
import json
import os
from pathlib import Path

from deep_pm.full_coordinate_batch import run
from deep_pm.full_coordinate_sources import reference_context
from deep_pm.io import digest


def fit(root, start, stop, workers, memory_gib, hours):
    admission = root / "admission/v24_reference_admission_summary.json"
    proof = json.loads((root / "admission/v22_fork_worker_equivalence_summary.json").read_text())
    if proof["reference_admission_sha256"] != digest(admission):
        raise ValueError("Worker comparison used a different physical reference")
    if proof["source_cores"] < 3 or proof["scientific_solutions"] <= 0:
        raise ValueError("Missing real-source worker comparison")
    # The tested read-only main graph is shared copy-on-write. Other physical
    # graphs still load by their actual group membership in each fresh child.
    expected = json.loads(admission.read_text())["graphs"]["0"]
    graph = root / "reference/component-0000/private_c0_unfiltered.npz"
    if reference_context(str(graph))[-1] != expected:
        raise ValueError("Main reference content changed")
    run(root, [], workers, memory_gib, hours, "receipt-validated", "fork", (start, stop))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("start", type=int)
    p.add_argument("stop", type=int)
    p.add_argument("--workers", type=int, required=True)
    p.add_argument("--memory-gib", type=float, required=True)
    p.add_argument("--hours", type=float, required=True)
    a = p.parse_args()
    if not os.environ.get("SLURM_JOB_ID") or not 0 < a.workers <= int(os.environ["SLURM_CPUS_PER_TASK"]):
        p.error("Use allocated Slurm workers")
    fit(a.root, a.start, a.stop, a.workers, a.memory_gib, a.hours)
