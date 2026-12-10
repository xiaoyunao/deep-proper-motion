"""Measure the combined long-baseline blind catalogue on independent spectral identities."""
import os
from pathlib import Path

import duckdb
import healpy as hp
import numpy as np

from .io import digest, save_json
from .reference_visits_v26 import read
from .spectroscopic_update_v26 import stats


def run(work):
    spectra = work / "closure/all-owners/private_mode_qso.parquet"
    roles = work / "identity/all-owners/calibration_roles.parquet"
    previous = read(work / "public/v26_qso_reference_independence_summary.json")
    if digest(spectra) != previous["spectral_sha256"] or digest(roles) != previous["role_sha256"]:
        raise ValueError("Spectral or reference identities changed")
    with duckdb.connect(config={"threads": "4", "memory_limit": "10GB"}) as db:
        db.execute("SET temp_directory=?", [os.environ["TMPDIR"]])
        data = db.execute("""
            SELECT b.q,b.ra,b.dec,b.quality_mode,b.reference_r,b.pm_e AS ours_pm_e,b.pm_n AS ours_pm_n,
                   b.xiao_pm_e,b.xiao_pm_n,b.nsc_pm_e,b.nsc_pm_n
            FROM read_parquet(?) b LEFT JOIN read_parquet(?) r ON b.external=r.physical_id
            WHERE b.quality_mode IN ('frozen_M0','added_long_joint') AND b.reference_r>=21 AND b.reference_r<23
              AND NOT coalesce(r.has_training,false)
              AND coalesce(r.calibration_role,'none') NOT IN ('multiple_reference_identities','conflicting_roles')
            """, [str(spectra),str(roles)]).fetchdf()
    if data.q.duplicated().any():
        raise ValueError("Repeated spectral identity")
    data["pixel"] = hp.ang2pix(16, data.ra.to_numpy()%360, data.dec.to_numpy(), lonlat=True)
    summary = dict(spatial={}, statistics={}, strict_three={}, source=previous["spectral_sha256"],
                   roles=previous["role_sha256"], nside=16, minimum_per_pixel=30)
    for lo in (21,22):
        key = f"{lo}_{lo+1}"
        group = data.loc[np.floor(data.reference_r)==lo]
        strict = group.dropna(subset=["xiao_pm_e","xiao_pm_n","nsc_pm_e","nsc_pm_n"])
        for mode in ("frozen_M0","added_long_joint"):
            baseline = next(r for r in previous["expanded"]["metrics"]
                            if r["mode"]==mode and r["magnitude"]==f"{lo}-{lo+1}")
            if (group.quality_mode.eq(mode).sum()!=baseline["ground"]["n"] or
                    strict.quality_mode.eq(mode).sum()!=baseline["strict_three"]["ours"]["n"]):
                raise ValueError("Mode or common-sample count differs from the independent readback")
        summary["statistics"][key] = stats(group)
        summary["spatial"][key] = [dict(pixel=int(pixel), **stats(part))
                                   for pixel,part in group.groupby("pixel") if len(part)>=30]
        summary["strict_three"][key] = {label:stats(strict.assign(
            ours_pm_e=strict[label+"_pm_e"], ours_pm_n=strict[label+"_pm_n"]))
            for label in ("ours","xiao","nsc")}
    save_json(work/"public/v26_long_joint_qso_summary.json", summary)


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion/v2.6")
