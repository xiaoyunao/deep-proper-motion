"""Read the projected color diagnostic from the saved held-galaxy fits."""
import argparse
from collections import defaultdict
import json
import os
from pathlib import Path

import numpy as np

from .io import digest, save_json
from .paper_readout_v25 import BASELINE, CLOSURE


def summarize(rows, published):
    exposure_sets = [set(), set()]
    for split, row in rows.values():
        exposure_sets[split].update(e for e, _, _ in row[-1])
    by_split = []
    for split in range(2):
        distinct = exposure_sets[split] - exposure_sets[1-split]
        blocks = defaultdict(lambda: np.zeros(2))
        diagnostic = []
        counted = 0
        for i, row in rows.values():
            if i != split:
                continue
            present = False
            for exposure, score, info in row[-1]:
                if exposure in distinct:
                    blocks[exposure] += (score, info)
                    diagnostic.append((score, info))
                    present = True
            counted += int(present)
        number = len(blocks)
        stable = published[str(split)]
        score, info = np.asarray(diagnostic).T
        if (number != stable["distinct_exposures"] or counted != stable["sources"]
                or not np.allclose([score.sum(), info.sum()],
                                   [stable["score_sum"], stable["design_information"]], rtol=1e-10)):
            raise ValueError("Held-galaxy score or population changed")
        slope = score.sum()/info.sum()
        # This is a sensitivity interval to unequal exposure weights. Galaxies
        # and reference offsets recur, so it is not an independent-source CI.
        a, b = np.asarray([blocks[key] for key in sorted(blocks)]).T
        weight = np.random.default_rng(251208+split).exponential(size=(512, number))
        sensitivity = np.quantile((weight@a)/(weight@b), [.025, .975])
        by_split.append((score, info, slope, sensitivity.tolist(), number, counted))
    upper = float(np.quantile(np.hstack([np.sqrt(values[1]) for values in by_split]), .995))
    xedges = np.linspace(0., upper, 41)
    yedges = np.linspace(-5., 5., 61)
    panels = []
    for score, info, slope, sensitivity, number, counted in by_split:
        x = np.sqrt(info)
        y = score / x
        hist = np.histogram2d(x, y, bins=(xedges, yedges))[0].astype(int)
        panels.append(dict(exposures=number, galaxies=counted, measurement_terms=len(x),
                           omitted_by_panel=int(len(x)-hist.sum()), hist=hist.tolist(),
                           slope=slope, exposure_reweighting_95=sensitivity))
    return dict(x_edges=xedges.tolist(), y_edges=yedges.tolist(), panels=panels)


def run(base, work):
    root = base/"joint"
    if digest(root/"catalogue/v22_catalogue_ownership_summary.json") != CLOSURE:
        raise ValueError("Changed science closure")
    plan = root/"registration/private_full_coordinate_plan.json"
    proof = json.loads((root/"catalogue/private_closure_binding.json").read_text())
    if digest(plan) != proof["plan_sha256"]:
        raise ValueError("Changed source plan")
    entries = json.loads(plan.read_text())["cores"]
    summary = work/"public/v25_held_galaxy_summary.json"
    published = json.loads(summary.read_text())
    if published["closure_sha256"] != CLOSURE:
        raise ValueError("Changed published galaxy audit")
    rows = {}
    for i, j in enumerate(np.linspace(0, len(entries)-1, published["cores"], dtype=int)):
        entry = entries[j]
        path = work/"private_held"/(entry["core"]+".json")
        record = json.loads(path.read_text())
        if record["core_input"] != entry["source_receipt_sha256"]:
            raise ValueError("Changed cached held identifiers")
        for row in record["private_motions"]:
            if row[0] not in rows or row[10] > rows[row[0]][1][10]:
                rows[row[0]] = i%2, row
    if len(rows) != published["fit_sample"]["n"]:
        raise ValueError("Changed galaxy denominator")
    diagnostics = summarize(rows, published["score_diagnostics"]["split"])
    save_json(work/"public/v25_dcr_score_density_summary.json",
              dict(baseline=BASELINE, closure_sha256=CLOSURE, upstream_summary_sha256=digest(summary),
                   **diagnostics, slurm_job=os.environ["SLURM_JOB_ID"],
                   scope="Density uses the precision-normalized geometry score after projection against source position and PM. "
                         "Coefficients hold the old reference zero points fixed. Exposure reweighting is conditional on this footprint."))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    if not os.getenv("SLURM_JOB_ID"):
        parser.error("Use a Slurm allocation")
    run(args.base, args.work)
