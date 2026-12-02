"""Check independently recomputed native and parallel reference state without loading both arrays."""
import argparse
import hashlib
import json
import os
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from deep_pm.io import digest, save_json


def field_hash(archive, field):
    h = hashlib.sha256()
    with archive.open(field+".npy") as f:
        for chunk in iter(lambda: f.read(4*1024*1024), b""):
            h.update(chunk)
    return h.digest()


def compare(source, stage, output, step, draws, robust):
    native = source/"checkpoints"
    trial = stage/"checkpoints"
    binding = json.loads((stage/"private_ordered_binding.json").read_text())
    if (binding["numeric_sha256"]!=digest(source/"private_numeric_binding.json")
            or binding["native_solution_sha256"]!=digest(source/"private_solution_binding.json")):
        raise ValueError("Different immutable inputs or estimator")
    inherited = json.loads((stage/"private_inherited_checkpoints.json").read_text())["keys"]
    keys = {f"irls-{step:03d}": ("weight","point","iterations","relative_normal_residual")}
    if robust:
        keys["robust"] = ("weight","point")
    for i in draws:
        keys[f"draw-{i:03d}"] = ("point",)
    evidence = {}
    for key, fields in keys.items():
        if key in inherited:
            raise ValueError("A reused checkpoint cannot establish equivalence")
        a, b = (d/(key+".npz") for d in (native,trial))
        if os.path.samefile(a,b):
            raise ValueError("Need independently written checkpoints")
        if any(digest(p)!=p.with_suffix(".sha256").read_text().strip() for p in (a,b)):
            raise ValueError("Changed signed checkpoint")
        with ZipFile(a) as orig, ZipFile(b) as alt:
            for field in fields:
                if field_hash(orig,field)!=field_hash(alt,field):
                    raise ValueError(f"Checkpoint field differs: {key} {field}")
        evidence[key] = list(fields)
    with np.load(native/f"irls-{step:03d}.npz") as a, np.load(trial/f"irls-{step:03d}.npz") as b:
        times = [float(x["elapsed_seconds"]) for x in (a,b)]
        iterations = int(a["iterations"])
    manifest = json.loads((source/"private_numeric_binding.json").read_text())
    save_json(output,dict(numeric_sha256=binding["numeric_sha256"], solver_binding_sha256=binding["native_solution_sha256"],
              driver_sha256=binding["driver_sha256"], operator_sha256=binding["operator_sha256"],
              component=manifest["component"]["component"],rows=manifest["component"]["measurements"],
              matched_npy_contents=evidence,byte_equal=True,irls_iterations=iterations,
              native_ordered_solve_seconds=times,slurm_job=os.environ["SLURM_JOB_ID"]))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("source","stage","output"):
        p.add_argument(name,type=Path)
    p.add_argument("--step",type=int,choices=range(7),required=True)
    p.add_argument("--draws",nargs="*",type=int,choices=range(48),default=[])
    p.add_argument("--robust",action="store_true")
    a=p.parse_args()
    if not os.getenv("SLURM_JOB_ID"):
        p.error("Run on a Slurm compute node")
    compare(a.source,a.stage,a.output,a.step,a.draws,a.robust)
