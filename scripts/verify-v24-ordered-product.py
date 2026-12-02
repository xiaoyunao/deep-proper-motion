"""Compare matrix products on one frozen physical component before changing any solver."""
import argparse
import json
import os
from pathlib import Path
from time import monotonic

import numpy as np
from numba import get_num_threads

from deep_pm import full_reference_solver as native
from deep_pm import ordered_reference_product as ordered
from deep_pm.io import digest, save_json
from deep_pm.zero_point import read_checkpoint


def run(directory, output, draw):
    binding = directory / "private_numeric_binding.json"
    manifest = json.loads(binding.read_text())
    solved = json.loads((directory / "v22_reference_component_summary.json").read_text())
    if digest(binding) != solved["numeric_binding_sha256"]:
        raise ValueError("Changed numeric binding")
    for name, sha in manifest["files"].items():
        if digest(directory / name) != sha:
            raise ValueError("Changed frozen input")
    ptr, groups, precision, values, names = [
        np.load(directory / (name + ".npy"), mmap_mode="r")
        for name in ("ptr", "groups", "precision", "values", "names")
    ]
    robust = read_checkpoint(directory / "checkpoints/robust.npz")
    problem = native.SchurProblem(ptr, groups, precision, values, robust["weight"], len(names))
    threads = get_num_threads()
    start = monotonic()
    offsets, rows, sources = ordered.group_rows(ptr, groups, len(names))
    weights = ordered.group_weights(rows, problem.w)
    cuts = ordered.group_cuts(offsets, threads)
    prepare_seconds = monotonic()-start
    rng = np.random.default_rng(45116)
    times = []
    for index in range(5):
        z = rng.standard_normal((len(names), 2))
        boot = np.ones(len(ptr)-1) if index % 2 == 0 else rng.exponential(size=len(ptr)-1)
        args = (ptr, groups, problem.w, problem.ai, boot, z)
        start = monotonic()
        expected = native.schur_product(*args, len(names))
        middle = monotonic()
        actual = ordered.product(*args, offsets, sources, weights, cuts)
        end = monotonic()
        if expected.tobytes() != actual.tobytes():
            raise ValueError(f"Matrix product differs, maximum absolute difference {np.max(np.abs(expected-actual))}")
        if index:
            times.append([middle-start, end-middle])
    draw_result = None
    if draw is not None:
        sequence = np.random.default_rng(45116+solved["component"])
        for _ in range(draw+1):
            boot = sequence.exponential(size=len(ptr)-1)
        archived = read_checkpoint(directory / "checkpoints" / f"draw-{draw:03d}.npz")["point"]
        start = monotonic()
        expected, serial_meta = problem.solve(boot, x0=robust["point"])
        middle = monotonic()
        # This isolated benchmark reuses the native CG algorithm and pin. Only
        # its matrix-vector callback is substituted; restore it before returning.
        original = native.schur_product
        def alternate(ptr, groups, w, ai, boot, z, ng):
            return ordered.product(ptr, groups, w, ai, boot, z, offsets, sources, weights, cuts)
        try:
            native.schur_product = alternate
            actual, parallel_meta = problem.solve(boot, x0=robust["point"])
        finally:
            native.schur_product = original
        end = monotonic()
        if not archived.tobytes() == expected.tobytes() == actual.tobytes():
            raise ValueError("Solved pre-gauge offsets differ from the signed native draw")
        if serial_meta["iterations"] != parallel_meta["iterations"]:
            raise ValueError("CG iteration count changed")
        draw_result = dict(index=draw, byte_equal_to_native_and_archive=True,
                           iterations=serial_meta["iterations"], serial_seconds=middle-start,
                           ordered_seconds=end-middle, relative_normal_residual=parallel_meta["relative_normal_residual"])
    save_json(output, dict(numeric_sha256=digest(binding), operator_sha256=digest(Path(ordered.__file__)),
              component=solved["component"], rows=len(groups), sources=len(ptr)-1, groups=len(names),
              threads=threads, matched_products=5, byte_equal=True, compilation_and_index_seconds=prepare_seconds,
              timed_serial_parallel_seconds=times, solved_draw=draw_result, slurm_job=os.environ["SLURM_JOB_ID"],
              scope="Same source and group reduction order. First product omitted from timing. Optional draw uses fixed final robust weights and the native convergence criteria."))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--draw", type=int, choices=range(48))
    args = parser.parse_args()
    if not os.getenv("SLURM_JOB_ID") or get_num_threads() > int(os.environ["SLURM_CPUS_PER_TASK"]):
        parser.error("Use allocated Slurm CPUs and cap NUMBA_NUM_THREADS")
    run(args.directory, args.output, args.draw)
