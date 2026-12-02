"""Replay signed IRLS state with a qualified parallel product in an independent directory."""
import argparse
import fcntl
import json
import os
from pathlib import Path
from time import monotonic
import weakref

import numpy as np
from numba import get_num_threads

from deep_pm import full_reference_solver as native
from deep_pm import full_reference_run
from deep_pm import ordered_reference_product as ordered
from deep_pm.io import digest, save_json
from deep_pm.zero_point import read_checkpoint


class TrialProduct:
    def __init__(self, output):
        self.output = output
        self.original = native.schur_product
        self.index = None
        self.current = None
        self.weights = None
        self.controls = []

    def __call__(self, ptr, groups, weights, ai, boot, z, ng):
        if self.index is None:
            self.index = ordered.group_rows(ptr, groups, ng)
            self.cuts = ordered.group_cuts(self.index[0], get_num_threads())
        offsets, rows, sources = self.index
        if self.current is None or self.current() is not weights:
            self.weights = None
            self.weights = ordered.group_weights(rows, weights)
            self.current = weakref.ref(weights)
            vector = np.random.default_rng(324110).standard_normal((ng,2))
            args = ptr, groups, weights, ai, boot, vector
            def parallel():
                return ordered.product(*args, offsets, sources, self.weights, self.cuts)
            parallel()
            pairs = []
            for _ in range(2 if not self.controls else 1):
                t = monotonic()
                original = self.original(*args, ng)
                middle = monotonic()
                candidate = parallel()
                end = monotonic()
                if original.tobytes() != candidate.tobytes():
                    raise ValueError("Actual full-component matrix product differs")
                pairs.append((middle-t,end-middle))
            self.controls.append(pairs)
            save_json(self.output/"v24_product_controls.json", dict(
                native_ordered_seconds=self.controls, threads=get_num_threads(),
                complete_rows=len(groups), byte_equal=True))
            if len(self.controls)==1 and np.median([a/b for a,b in pairs]) < 1.25:
                raise RuntimeError("Measured full-component speedup below 1.25")
        return ordered.product(ptr, groups, weights, ai, boot, z, offsets, sources,
                               self.weights, self.cuts)


def run(source, output, start_draw, stop_draw):
    source, output = source.resolve(), output.resolve()
    if source==output or source in output.parents or output in source.parents:
        raise ValueError("Use separate staging outside the frozen solver output")
    output.mkdir(exist_ok=True,parents=True)
    with (output/"private_ordered.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        trial(source, output, start_draw, stop_draw)


def trial(source, output, start_draw, stop_draw):
    numeric = source/"private_numeric_binding.json"
    solution = source/"private_solution_binding.json"
    manifest = json.loads(numeric.read_text())
    ticket = json.loads(solution.read_text())
    if (ticket["numeric_sha256"]!=digest(numeric) or ticket["bootstrap_draws"]!=48
            or ticket["implementation_sha256"]!=digest(Path(full_reference_run.__file__))
            or ticket["solver_sha256"]!=digest(Path(native.__file__))
            or ticket["seed"]!=45116+manifest["component"]["component"]):
        raise ValueError("Changed native input or estimator")
    for name, signature in manifest["files"].items():
        if digest(source/name)!=signature:
            raise ValueError("Changed immutable numeric file")
    work = output/"checkpoints"
    work.mkdir(exist_ok=True)
    binding = dict(numeric_sha256=digest(numeric), native_solution_sha256=digest(solution),
                   operator_sha256=digest(Path(ordered.__file__)), driver_sha256=digest(Path(__file__)),
                   seed=ticket["seed"],draws=[start_draw,stop_draw])
    marker = output/"private_ordered_binding.json"
    if marker.exists() and json.loads(marker.read_text())!=binding:
        raise ValueError("Incompatible ordered replay")
    if not marker.exists() and any(work.iterdir()):
        raise ValueError("Unbound checkpoints")
    save_json(marker,binding)
    inherited = []
    for key in [f"irls-{i:03d}" for i in range(7)]+["robust"]:
        incoming = source/"checkpoints"/(key+".npz")
        target = work/incoming.name
        sig = incoming.with_suffix(".sha256")
        if sig.is_file() and not target.exists():
            if digest(incoming)!=sig.read_text().strip():
                raise ValueError("Damaged native checkpoint")
            os.link(incoming,target)
        if target.exists() and incoming.exists() and os.path.samefile(target,incoming):
            target_sig = target.with_suffix(".sha256")
            if not target_sig.exists():
                os.link(sig,target_sig)
            if not os.path.samefile(sig,target_sig):
                raise ValueError("Inherited checksum does not belong to its checkpoint")
            inherited.append(key)
    save_json(output/"private_inherited_checkpoints.json", dict(keys=inherited, binding=binding))
    ptr,groups,precision,values,names = [
        np.load(source/(key+".npy"),mmap_mode="r",allow_pickle=False)
        for key in ("ptr","groups","precision","values","names")]
    callback = TrialProduct(output)
    # Only this isolated, single-process trial switches the frozen solver's matvec.
    # The native solve, robust objective, convergence tests and generator are unchanged.
    original = native.schur_product
    try:
        native.schur_product = callback
        if not (work/"robust.sha256").is_file():
            # One native draw gives a restartable robust state and a pre-gauge check.
            # The return value after centering this one draw is unused.
            native.fit_component(ptr, groups, precision, values, names, draws=1,
                                 seed=ticket["seed"], checkpoint=work)
        robust = read_checkpoint(work/"robust.npz")
        problem = native.SchurProblem(ptr,groups,precision,values,robust["weight"],len(names))
        from deep_pm.zero_point import write_checkpoint
        rng = np.random.default_rng(ticket["seed"])
        for index in range(stop_draw):
            draw_weights = rng.exponential(size=len(ptr)-1)
            path = work/f"draw-{index:03d}.npz"
            if index<start_draw or read_checkpoint(path) is not None:
                continue
            point, meta = problem.solve(draw_weights,x0=robust["point"])
            write_checkpoint(path,point=point)
            print("ORDERED_DRAW",index,meta,flush=True)
    finally:
        native.schur_product = original
    save_json(output/"private_ordered_completion.json", dict(
        binding=binding, inherited=inherited, robust_sha256=digest(work/"robust.npz"),
        requested_draw_checksums={str(i):digest(work/f"draw-{i:03d}.npz") for i in range(start_draw,stop_draw)},
        slurm_job=os.environ["SLURM_JOB_ID"], qualification="Independent output pending native checkpoint comparison"))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path);p.add_argument("output",type=Path)
    p.add_argument("--draw-range",nargs=2,type=int,required=True)
    a=p.parse_args()
    if (not os.getenv("SLURM_JOB_ID") or get_num_threads()>int(os.environ["SLURM_CPUS_PER_TASK"])
            or not 0<=a.draw_range[0]<a.draw_range[1]<=48):
        p.error("Use assigned Slurm CPUs and a valid, nonempty draw interval")
    run(a.source,a.output,*a.draw_range)
