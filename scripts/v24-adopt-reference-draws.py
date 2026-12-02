"""Validate staged bootstrap solutions against the native reference before resuming its writer."""
import argparse
import json
import os
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from deep_pm.io import digest, save_json


def signed(path):
    signature = path.with_suffix(".sha256").read_text().strip()
    if digest(path) != signature:
        raise ValueError(f"Changed checkpoint {path.name}")
    return signature


def compare_arrays(left, right, fields):
    with ZipFile(left) as a, ZipFile(right) as b:
        for key in fields:
            name = key + ".npy"
            with a.open(name) as first, b.open(name) as second:
                while True:
                    chunk = first.read(4 * 1024 * 1024)
                    if chunk != second.read(4 * 1024 * 1024):
                        raise ValueError(f"Independent {key} contents differ for {left.name}")
                    if not chunk:
                        break


def validate(source, main, stages, proof):
    numeric = source / "private_numeric_binding.json"
    solution = source / "private_solution_binding.json"
    ticket = json.loads(solution.read_text())
    qualification = json.loads(proof.read_text())
    keys = dict(numeric_sha256=digest(numeric), native_solution_sha256=digest(solution),
                seed=ticket["seed"], driver_sha256=qualification["driver_sha256"],
                operator_sha256=qualification["operator_sha256"])
    if (not qualification["byte_equal"] or keys["numeric_sha256"] != qualification["numeric_sha256"]
            or keys["native_solution_sha256"] != qualification["solver_binding_sha256"]
            or ticket["numeric_sha256"] != keys["numeric_sha256"] or ticket["bootstrap_draws"] != 48):
        raise ValueError("Qualification, graph or bootstrap definition changed")
    checkpoints = source / "checkpoints"
    # Local native SE filtering can prune graph groups. The signed numerical
    # export gives the actual dimensions in the estimator.
    shape = (len(np.load(source / "names.npy", mmap_mode="r", allow_pickle=False)), 2)
    native_robust = checkpoints / "robust.npz"
    main_robust = main / "checkpoints/robust.npz"
    if os.path.samefile(native_robust, main_robust):
        raise ValueError("Independent weight comparison needs two solves")
    native_hash, main_hash = signed(native_robust), signed(main_robust)
    if native_hash != main_hash:
        compare_arrays(native_robust, main_robust, ("weight", "point"))
    native_draw, main_draw = checkpoints / "draw-000.npz", main / "checkpoints/draw-000.npz"
    if os.path.samefile(native_draw, main_draw):
        raise ValueError("Missing independent bootstrap comparison")
    signed(native_draw)
    signed(main_draw)
    compare_arrays(native_draw, main_draw, ("point",))
    selected = {}
    receipts = []
    for stage in stages:
        marker = stage / "private_ordered_completion.json"
        result = json.loads(marker.read_text())
        binding = json.loads((stage / "private_ordered_binding.json").read_text())
        if (binding != result["binding"] or any(binding.get(k) != v for k, v in keys.items())
                or result["robust_sha256"] != main_hash
                or signed(stage / "checkpoints/robust.npz") != main_hash):
            raise ValueError("Different staged inputs, weights or estimator")
        low, high = binding["draws"]
        if not 0 <= low < high <= 48 or set(result["requested_draw_checksums"]) != {str(i) for i in range(low,high)}:
            raise ValueError("Incomplete draw interval")
        for i in range(low, high):
            if i in selected:
                raise ValueError("Overlapping requested ranges")
            name = f"draw-{i:03d}.npz"
            src = stage / "checkpoints" / name
            sig = signed(src)
            if sig != result["requested_draw_checksums"][str(i)]:
                raise ValueError("Changed staged draw")
            with np.load(src, allow_pickle=False) as sample:
                point = sample["point"]
                if point.shape != shape or point.dtype != np.float64 or not np.isfinite(point).all():
                    raise ValueError("Invalid pre-gauge offsets")
            dst = checkpoints / name
            if dst.exists():
                # A partially installed link can be resumed. An independently
                # written checkpoint must be complete and agree before reuse.
                if not os.path.samefile(src, dst):
                    signed(dst)
                    compare_arrays(src, dst, ("point",))
            elif dst.with_suffix(".sha256").exists():
                raise ValueError("Native signature has no corresponding data")
            selected[i] = (src, dst)
        receipts.append(dict(interval=[low, high], job=result["slurm_job"], receipt_sha256=digest(marker)))
    return selected, dict(numeric_sha256=keys["numeric_sha256"], solver_binding_sha256=keys["native_solution_sha256"],
                          native_robust_sha256=native_hash, ordered_robust_sha256=main_hash,
                          qualification_sha256=digest(proof), equal_independent_draw=0, ranges=receipts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "main", "proof", "receipt"):
        parser.add_argument(key, type=Path)
    parser.add_argument("stages", nargs="+", type=Path)
    parser.add_argument("--install-while-native-stopped", action="store_true")
    args = parser.parse_args()
    if not os.getenv("SLURM_JOB_ID"):
        parser.error("Run on an allocated node")
    selected, evidence = validate(args.source, args.main, args.stages, args.proof)
    if args.install_while_native_stopped:
        for src, dst in selected.values():
            if not dst.exists():
                os.link(src, dst)
            sig = dst.with_suffix(".sha256")
            if not sig.exists():
                if not os.path.samefile(src, dst):
                    raise ValueError("An independent file lost its signature")
                os.link(src.with_suffix(".sha256"), sig)
    save_json(args.receipt, dict(**evidence, validated_indices=sorted(selected),
              installed_or_reused=args.install_while_native_stopped, slurm_job=os.environ["SLURM_JOB_ID"]))


if __name__ == "__main__":
    main()
