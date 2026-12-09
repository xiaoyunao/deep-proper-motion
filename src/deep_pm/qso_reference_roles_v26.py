"""Read quasar accuracy after excluding physical members used by the reference fit."""
import os
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd

from .alias_closure_v25 import literal
from .io import digest, save_json
from .paper_readout_v25 import verified
from .reference_visits_v26 import read
from .spectroscopic_update_v26 import stats


def measure(rows):
    counts=rows.calibration_role.value_counts().to_dict()
    exclude=rows.has_training | rows.calibration_role.isin(["conflicting_roles","multiple_reference_identities"])
    metrics=[]
    for (interval,mode),g in rows.groupby(["mag_bin","quality_mode"],observed=True):
        use=g.loc[~exclude.loc[g.index]]
        strict=use.dropna(subset=["xiao_pm_e","xiao_pm_n","nsc_pm_e","nsc_pm_n"])
        metrics.append(dict(magnitude=str(interval),mode=mode,all_matches=len(g),
            withheld=len(g)-len(use),ground=stats(use),
            strict_three={label:stats(strict.assign(ours_pm_e=strict[label+"_pm_e"],
                ours_pm_n=strict[label+"_pm_n"])) for label in ("ours","xiao","nsc")}))
    return dict(n=len(rows),roles=counts,withheld=int(exclude.sum()),independent=len(rows)-int(exclude.sum()),metrics=metrics)


def run(base):
    root=base/"v2.4/joint"
    work=base/"v2.6"
    directory=work/"identity/all-owners"
    paths=directory/"calibration_roles.parquet"
    binding=read(directory/"calibration_roles.json")
    results=read(work/"public/v26_ground_mode_validation_summary.json")
    if results["closure"]!=binding["ownership_sha256"] or digest(paths)!=binding["file_sha256"]:
        raise ValueError("Different ground ownership for the spectral and reference evidence")
    blind=work/"closure/all-owners/private_mode_qso.parquet"
    if digest(blind)!=results["private_qso_sha256"]:
        raise ValueError("Changed competitive spectral pairs")
    qdir=root/"assessment/qso"
    old=qdir/"private_final_spectral_pairing.parquet"
    verified(old,qdir/"v24_spectral_pairing_summary.json","private_pair_sha256")
    new=work/"private_spectra/incremental_three.parquet"
    if digest(new)!=read(work/"public/v26_matterhorn_strict_summary.json")["sha256"]:
        raise ValueError("Changed formal new spectra")
    cols="reference_r,ours_pm_e,ours_pm_n,xiao_pm_e,xiao_pm_n,nsc_pm_e,nsc_pm_n"
    with duckdb.connect() as db:
        db.execute("SET threads=6")
        db.execute("SET memory_limit='12GB'")
        db.execute("SET temp_directory=?", [os.environ["TMPDIR"]])
        db.execute(f"ATTACH {literal(root/'catalogue/catalogue.duckdb')} AS m0 (READ_ONLY)")
        db.execute(f"CREATE VIEW roles AS SELECT * FROM read_parquet({literal(paths)})")
        db.execute(f"""CREATE TEMP VIEW originals AS SELECT CAST(ours_external AS BIGINT) AS src,
              'historical' AS selection,{cols} FROM read_parquet({literal(old)}) WHERE ours_pm_e IS NOT NULL
              UNION ALL SELECT CAST(external AS BIGINT),'matterhorn',{cols} FROM read_parquet({literal(new)})
              WHERE ours_pm_e IS NOT NULL""")
        frozen=db.sql("""SELECT o.*,s.member_sha256 AS physical_id,coalesce(r.has_training,false) AS has_training,
                   coalesce(r.calibration_role,'no_reference_member_evidence') AS calibration_role
                   FROM originals o JOIN m0.accepted s USING(src)
                   LEFT JOIN roles r ON r.physical_id=s.member_sha256""").fetchdf()
        current=db.execute("""SELECT b.external AS physical_id,quality_mode,reference_r,pm_e AS ours_pm_e,
                   pm_n AS ours_pm_n,xiao_pm_e,xiao_pm_n,nsc_pm_e,nsc_pm_n,coalesce(r.has_training,false) AS has_training,
                   coalesce(r.calibration_role,'no_reference_member_evidence') AS calibration_role
                   FROM read_parquet(?) b LEFT JOIN roles r ON r.physical_id=b.external""",[str(blind)]).fetchdf()
    if (len(frozen)!=results["m0_alone"] or len(current)!=results["combined_matches"] or
            any(d.physical_id.duplicated().any() for d in (frozen,current))):
        raise ValueError("Spectral denominator or ground identity changed")
    frozen["quality_mode"]="frozen_M0"
    for d in (frozen,current):
        d["mag_bin"]=pd.cut(d.reference_r,[20,21,22,23],right=False,labels=["20-21","21-22","22-23"])
        if not np.isfinite(d[["ours_pm_e","ours_pm_n"]]).all().all():
            raise ValueError("Non-finite catalogue validation state")
    save_json(work/"public/v26_qso_reference_independence_summary.json",dict(
        frozen=measure(frozen),new_matterhorn=measure(frozen[frozen.selection.eq("matterhorn")]),expanded=measure(current),
        role_sha256=binding["file_sha256"],spectral_sha256=results["private_qso_sha256"],
        definition="Exclude overlap with physical identities in the solved galaxy training index and mixed reference members. "
        "One-to-one spectral and source identities remain fixed. This tests direct member overlap, not every possible "
        "image blend or indirect covariance through shared calibration groups."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
