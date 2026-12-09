"""Check the full reference and colour readers on real, already signed visit shards."""
import os
from pathlib import Path

import numpy as np
import pandas as pd

from .color_trial_v26 import core_model
from .held_sky_v26 import solve
from .io import digest, save_json
from .reference_visits_v26 import read


def run(base,archive=None):
    root = base / "v2.4/joint"
    work = base / "v2.6"
    entries = read(root / "registration/private_full_coordinate_plan.json")["cores"][:240]
    frames = []
    for entry in entries:
        table = work / "visits" / (entry["core"] + ".parquet")
        receipt = read(table.with_suffix(".json"))
        if not receipt["rows"]:
            continue
        if digest(table) != receipt["sha256"]:
            raise ValueError("Changed checked visits")
        visits = pd.read_parquet(table)
        token = pd.util.hash_pandas_object(visits.reference, index=False).to_numpy()
        frames.append(visits[(token % 96 == 0) | ~visits.is_holdout])
    frame = pd.concat(frames, ignore_index=True)
    ready = {c["component"] for c in read(root/"graph/v22_global_graph_summary.json")["components"] if c["status"] == "ready"}
    stats = {}
    sample = work / ("private_colour_draw_check" if archive else "private_reference_check")
    (sample/"v2.6/private_colour").mkdir(parents=True,exist_ok=True)
    old = sample/"v2.4"
    if not old.exists():
        old.symlink_to(root.parent,target_is_directory=True)
    for comp, part in frame[frame.component.isin(ready)].groupby("component"):
        graph = root/f"reference/component-{comp:04d}/private_c0_unfiltered.npz"
        held = part[part.is_holdout]
        if held.empty:
            continue
        # A bounded independent selection suffices to test every covariance and
        # draw layout. This is a numerical check within the sampled origins.
        identities = np.unique(held.reference)[:256]
        fits, sha = solve(held[held.reference.isin(identities)], graph)
        if fits and not np.isfinite(np.asarray([[r["e"],r["n"],r["se"],r["sn"]] for r in fits])).all():
            raise ValueError("Nonfinite state")
        result = core_model(sample, int(comp), part.reset_index(drop=True),archive)
        stats[str(comp)] = dict(finite=len(fits),graph=sha,retained_fields=list(result.get("conditions",{})),
                                dcr_status=result["status"],bootstrap=result.get("bootstrap",{}))
    if not any(g["finite"] for g in stats.values()):
        raise ValueError("Pilot has no finite held state")
    name="v26_colour_draw_check_summary.json" if archive else "v26_reference_numerics_summary.json"
    save_json(work/"public"/name,
              dict(origins=len(entries),components=stats,scope="Bounded real-input numerical verification only"))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    import sys
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",Path(sys.argv[1]) if len(sys.argv)>1 else None)
