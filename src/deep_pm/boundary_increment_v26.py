"""Recover J2015.5 ownership of already fitted boundary tracks from signed members."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from .exposure_catalogues import inside
from .incremental_catalogue_v26 import FIELDS, flatten, registry
from .astrometry import project, years
from .coordinate_metric import fit_vector_motion, forward_jacobian, native_covariance
from .held_sky_v26 import calibration
from .selection_semantics import survey_shapes
from .standard_motion import icrs_motion
from .continuous_reference import verify_directory
from .io import digest, save_json
from .precision_v03 import calibration_groups
from .reference_visits_v26 import read

OUTPUT = FIELDS.append(pa.field("initial_member_key", pa.string())).append(pa.field("owner", pa.string()))



def sky_owner(ra, dec, entries, axes):
    match = ((ra - axes[:, 0]) % 360 < axes[:, 1] - axes[:, 0]) & (dec >= axes[:, 2]) & (dec < axes[:, 3])
    where = np.flatnonzero(match)
    if len(where) > 1:
        raise ValueError("Overlapping physical owners at J2015.5")
    return entries[where[0]]["core"] if len(where) else None


def one(task):
    base, index = task
    root = base / "v2.4/joint"
    work = base / "v2.6"
    entries, axes = registry(root)
    entry = entries[index]
    name = entry["core"]
    parent = work / "incremental" / (name + ".parquet")
    proof = read(parent.with_suffix(".json"))
    if proof["ticket"]["input"] != entry["source_receipt_sha256"] or digest(parent) != proof["sha256"]:
        raise ValueError("Different origin candidates")
    dest = work / "boundary" / parent.name
    dest.parent.mkdir(exist_ok=True)
    marker = dest.with_suffix(".json")
    ticket = dict(input=entry["source_receipt_sha256"], candidates=proof["sha256"], code=digest(Path(__file__)))
    if marker.exists():
        old = read(marker)
        if old["ticket"] != ticket or digest(dest) != old["sha256"]:
            raise ValueError("Different boundary inputs")
        return old
    specs = pd.read_parquet(parent, filters=[("status", "=", "cross_owner_deferred")],
                            columns=["ids", "member_key", "component", "graph", "supported"])
    output = []
    if len(specs):
        source = Path(entry["source"])
        if digest(verify_directory(source, ("detections.csv",))) != ticket["input"]:
            raise ValueError("Changed physical visit data")
        wanted = {i for ids in specs.ids for i in ids}
        parts = [chunk[chunk.detection_id.isin(wanted)]
                 for chunk in pd.read_csv(source/"detections.csv", chunksize=130000, low_memory=False)]
        obs = pd.concat(parts, ignore_index=True)
        if len(obs) != len(wanted) or set(obs.detection_id) != wanted:
            raise ValueError("Incomplete or repeated detection members")
        obs["group"] = calibration_groups(obs)
        assigned = obs.set_index("detection_id", drop=False)
        for comp, batch in specs.groupby("component"):
            graph = root / f"reference/component-{comp:04d}/private_c0_unfiltered.npz"
            center, names, offsets, draws, gcov, signature = calibration(graph)
            if set(batch.graph) != {signature}:
                raise ValueError("Changed boundary calibration")
            ids = {det for track in batch.ids for det in track}
            frame = assigned.loc[assigned.index.isin(ids)].reset_index(drop=True)
            groups = names.get_indexer(frame["group"])
            if np.any(groups < 0):
                raise ValueError("Missing original physical group")
            jac = forward_jacobian(frame.ra_deg, frame.dec_deg, center)
            inv = np.linalg.inv(jac)
            common = inv @ gcov[groups] @ inv.transpose(0, 2, 1)
            support = np.diagonal(common, axis1=1, axis2=2).max(axis=1) <= 12.**2
            fixed = project(frame.ra_deg, frame.dec_deg, center) - offsets[groups]
            raw = frame[["sigma_east_mas", "sigma_north_mas"]].to_numpy()
            cov = jac @ native_covariance(raw, 50.) @ jac.transpose(0, 2, 1)
            times = years(frame.observation_time)
            indexer = pd.Index(frame.detection_id)
            for initial in batch.itertuples(index=False):
                ix = indexer.get_indexer(initial.ids)
                if min(ix) < 0:
                    raise ValueError("Missing saved boundary member")
                ix = ix[support[ix]]
                if len(ix) != initial.supported:
                    raise ValueError("Changed reference support for deferred state")
                # Members, order, weights, reference draws and epoch follow the
                # original source fitter; only output ownership is evaluated globally.
                model = fit_vector_motion(fixed[ix], times[ix], cov[ix], 2015.5)
                response = np.einsum("pni,ndi->dp", model.influence, draws[groups[ix]])
                state = icrs_motion(*model.coeff, center, model.cov + np.cov(response, rowvar=False))
                if np.linalg.eigvalsh(state["covariance"]).min() <= 0:
                    raise ValueError("Invalid reproduced boundary covariance")
                sub = frame.iloc[ix]
                shapes = survey_shapes(sub.survey.to_numpy(), sub.morphology.to_numpy(float))
                both = sub.survey.nunique() == 2
                if both:
                    mode = "joint_multi_epoch" if len(ix) > 2 else "joint_two_epoch"
                else:
                    mode = "sdss_only" if sub.survey.iloc[0] == "SDSS" else "nsc_only"
                distance = np.sqrt(np.einsum("ni,nij,nj->n", model.residual, np.linalg.inv(cov[ix]), model.residual))
                residual = float(np.quantile(distance, .68))
                days = int(np.unique(np.floor(sub.observation_time)).size)
                flags = [flag for flag, include in [
                    ("zero_residual_dof", len(ix) == 2), ("large_formal_error", max(state["pm_error_masyr"]) > 10),
                    ("large_residual", residual > 3), ("single_tt_day", days < 2),
                    ("extended_or_unknown_shape", not shapes["nsc_class_star"]["valid_only_pass"])] if include]
                row = flatten(dict(state, **shapes, detection_ids=sub.detection_id.tolist(), component=signature,
                                   status="finite_candidate", reference_epoch=2015.5, pm_solution_mode=mode,
                                   quality_flags=flags, astrometric_support=len(ix), independent_tt_days=days,
                                   time_baseline_yr=model.span, residual_dof=2*len(ix)-4,
                                   normalized_residual_p68=residual, physical_groups=sub["group"].tolist(),
                                   robust_weight=model.weight), int(comp))
                owner = sky_owner(row["ra"], row["dec"], entries, axes)
                if owner == name or inside(row["ra"], row["dec"], entry["spec"]):
                    raise ValueError("Deferred state unexpectedly lies in its origin")
                if owner is None:
                    row["status"] = "outside_registered_footprint"
                output.append(dict(row, owner=owner, initial_member_key=initial.member_key))
    draft = dest.with_suffix(".part")
    pq.write_table(pa.Table.from_pylist(output, schema=OUTPUT), draft, compression="zstd")
    draft.replace(dest)
    record = dict(ticket=ticket, sha256=digest(dest), deferred=len(specs),
                  with_owner=sum(row["owner"] is not None for row in output))
    save_json(marker, record)
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sample", choices=["ordinary", "s82", "all"])
    parser.add_argument("start", type=int)
    parser.add_argument("stop", type=int)
    parser.add_argument("workers", type=int)
    args = parser.parse_args()
    if not os.getenv("SLURM_JOB_ID") or not 1 <= args.workers <= int(os.environ["SLURM_CPUS_PER_TASK"]):
        parser.error("Use allocated Slurm CPUs")
    base = Path(os.environ["PSCRATCH"]) / "deep-proper-motion"
    entries, _ = registry(base / "v2.4/joint")
    indices = list(range(len(entries)))
    if args.sample == "ordinary":
        indices = np.linspace(0, len(entries)-1, 8, dtype=int)
    elif args.sample == "s82":
        known = {p.stem for p in (base/"v2.5/private_s82_exit").glob("*.parquet")}
        indices = [i for i, entry in enumerate(entries) if entry["core"] in known]
        if len(indices) != 397:
            raise ValueError("S82 footprint changed")
    if not 0 <= args.start < args.stop <= len(indices):
        parser.error("Invalid cohort range")
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        records = list(pool.map(one, [(base, i) for i in indices[args.start:args.stop]]))
    save_json(base/f"v2.6/public/v26_boundary_{args.sample}_{args.start}_{args.stop}_summary.json",
              dict(origins=len(records), deferred=sum(r["deferred"] for r in records),
                   with_owner=sum(r["with_owner"] for r in records)))
