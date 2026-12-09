"""Read verified variance decompositions into a time-baseline/variance distribution."""
from pathlib import Path
import os

import numpy as np
import pandas as pd

from .io import digest, save_json
from .reference_visits_v26 import read
from .variance_footprint_v26 import weighted


def run(work):
    receipt = work / "public/v26_error_budget_summary.json"
    expected = read(receipt)
    files = sorted((work / "private_error").glob("*.parquet"))
    if len(files) != expected["cores"]:
        raise ValueError("Error-budget sampling frame is incomplete")
    pieces = []
    for path in files:
        proof = read(path.with_suffix(".json"))
        if digest(path) != proof["sha"]:
            raise ValueError("Variance sample changed after fitting")
        if proof["n"]:
            sample = pd.read_parquet(path, columns=["r", "single", "span", "trace", "weight"])
            if len(sample) != proof["n"]:
                raise ValueError("Variance record count differs")
            pieces.append(sample)
    sources = pd.concat(pieces, ignore_index=True)
    if len(sources) != expected["sampled"]:
        raise ValueError("Source denominator differs")
    time = np.arange(0., np.ceil(sources.span.max()) + 1.01, .5)
    fraction = np.linspace(0., 1., 51)
    groups = {}
    for (mag, single), subset in sources.groupby([sources.r.astype(int), "single"]):
        traces = np.stack(subset.trace)
        if not np.allclose(traces.sum(axis=1), 1., atol=2e-5):
            raise ValueError("The conditional variance fractions do not close")
        value = np.clip(traces[:,0], 0, 1)
        counts = np.histogram2d(subset.span, value, bins=[time, fraction])[0]
        if int(counts.sum()) != len(subset):
            raise ValueError("Variance axes exclude a sampled source")
        # Source counts reveal actual support. The median curve uses the
        # inherited inclusion weights, so a sparse core cannot dominate it.
        med = []
        for lo in range(len(time)-1):
            index = (subset.span >= time[lo]) & (subset.span < time[lo+1])
            med.append(weighted(value[index], subset.weight[index])[1] if index.sum() >= 20 else None)
        runs = "single" if single else "multiple"
        groups[f"{mag}/{runs}"] = dict(n=len(subset), counts=counts.astype(int), weighted_median=med)
    save_json(work / "public/v26_error_density_summary.json",
              dict(time=time, fraction=fraction, groups=groups, receipt=digest(receipt),
                   axes="Actual joint years, SDSS fraction of the full conditional PM covariance trace"))


if __name__ == "__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm for private source records")
    run(Path(os.environ["PSCRATCH"]) / "deep-proper-motion/v2.6")
