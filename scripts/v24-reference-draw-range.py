"""Evaluate a disjoint range of frozen bootstrap draws on a Slurm allocation."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import fcntl
import json
from multiprocessing import get_context
import os
from pathlib import Path

import numpy as np

from deep_pm import full_reference_run, full_reference_solver
from deep_pm.io import digest, save_json
from deep_pm.zero_point import read_checkpoint


def run(source, output, start, stop, workers, compare):
    # The original checkpoint directory stays under the native solver's sole ownership.
    source, output = source.resolve(), output.resolve()
    if source == output or source in output.parents or output in source.parents:
        raise ValueError("Use a separate staging directory")
    output.mkdir(parents=True, exist_ok=True)
    with (output / "private_range.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        evaluate_range(source, output, start, stop, workers, compare)


def evaluate_range(source, output, start, stop, workers, compare):
    numeric = source / "private_numeric_binding.json"
    solution = source / "private_solution_binding.json"
    manifest = json.loads(numeric.read_text())
    ticket = json.loads(solution.read_text())
    if (ticket["numeric_sha256"] != digest(numeric)
            or ticket["implementation_sha256"] != digest(Path(full_reference_run.__file__))
            or ticket["solver_sha256"] != digest(Path(full_reference_solver.__file__))
            or ticket["bootstrap_draws"] != 48
            or ticket["seed"] != 45116 + manifest["component"]["component"]):
        raise ValueError("Reference inputs, implementation or bootstrap sequence changed")
    for name, signature in manifest["files"].items():
        if digest(source / name) != signature:
            raise ValueError("Numeric export checksum changed")
    native = source / "checkpoints"
    robust = read_checkpoint(native / "robust.npz")
    if robust is None:
        raise ValueError("Final robust weights are still pending")
    binding = dict(solution_sha256=digest(solution), numeric_sha256=digest(numeric),
                   robust_sha256=(native / "robust.sha256").read_text().strip(),
                   seed=ticket["seed"], start=start, stop=stop)
    marker = output / "private_range_binding.json"
    if marker.exists() and json.loads(marker.read_text()) != binding:
        raise ValueError("Incompatible saved range")
    if not marker.exists() and any(output.glob("draw-*")):
        raise ValueError("Unbound draw files in the staging directory")
    save_json(marker, binding)
    ptr, groups, precision, values, names = [
        np.load(source / (name + ".npy"), mmap_mode="r", allow_pickle=False)
        for name in ("ptr", "groups", "precision", "values", "names")
    ]
    rng = np.random.default_rng(ticket["seed"])
    tasks = []
    for index in range(stop):
        path = output / f"draw-{index:03d}.npz"
        if index >= start and read_checkpoint(path) is None:
            tasks.append((index, rng.bit_generator.state, path))
        # The native solver consumes one exponential vector per physical reference
        # draw, including earlier indices handled by a different allocation.
        rng.exponential(size=len(ptr)-1)
    if tasks:
        solver = full_reference_solver
        problem = solver.SchurProblem(ptr, groups, precision, values, robust["weight"], len(names))
        with ProcessPoolExecutor(max_workers=min(workers, len(tasks)), mp_context=get_context("fork"),
                                 initializer=solver._init_draw_worker,
                                 initargs=(problem, robust["point"])) as pool:
            for _ in pool.map(solver._parallel_draw, tasks):
                pass
    signatures = {}
    for index in range(start, stop):
        filename = f"draw-{index:03d}.npz"
        value = read_checkpoint(output / filename)["point"]
        if value.shape != robust["point"].shape or not np.isfinite(value).all():
            raise ValueError("Invalid draw")
        if compare:
            reference = read_checkpoint(native / filename)
            if reference is None:
                raise ValueError("Missing native comparison draw")
            expected = reference["point"]
            if value.dtype != expected.dtype or value.tobytes() != expected.tobytes():
                raise ValueError("Draw differs from native pre-gauge checkpoint")
        signatures[filename] = digest(output / filename)
    save_json(output / "private_range_completion.json", dict(
        binding=binding, files=signatures, workers=workers, compared_to_native=compare,
        slurm_job=os.environ["SLURM_JOB_ID"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("start", type=int)
    parser.add_argument("stop", type=int)
    parser.add_argument("--workers", type=int, required=True)
    parser.add_argument("--compare", action="store_true")
    args = parser.parse_args()
    if (not os.getenv("SLURM_JOB_ID") or not 0 <= args.start < args.stop <= 48
            or not 1 <= args.workers <= int(os.environ.get("SLURM_CPUS_PER_TASK", 0))):
        parser.error("Use allocated workers and a valid half-open draw range")
    run(args.source, args.output, args.start, args.stop, args.workers, args.compare)
