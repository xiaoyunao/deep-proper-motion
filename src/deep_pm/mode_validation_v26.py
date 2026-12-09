"""Blind QSO and common-epoch HLC performance for each retained PM solution mode."""
import os
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from . import footprint_qso_v24 as pairing
from .exposure_catalogues import coordinates
from .io import digest, save_json
from .paper_readout_v25 import verified
from .reference_visits_v26 import read
from .spectroscopic_update_v26 import stats
from .stripe82_comparison_v24 import stats as stellar_stats


def spectral_parent(base):
    work=base/"v2.6"
    qdir=base/"v2.4/joint/assessment/qso"
    path=qdir/"private_final_spectral_pairing.parquet"
    verified(path,qdir/"v24_spectral_pairing_summary.json","private_pair_sha256")
    names=["ra","dec","reference_r","xiao_pm_e","xiao_pm_n","nsc_pm_e","nsc_pm_n"]
    old=pd.read_parquet(path,columns=names)
    ext=work/"private_spectra"
    new=pd.read_parquet(ext/"matterhorn_nominal.parquet",
                        columns=["ra","dec","prior_nominal_neighbor","isolated_target"])
    all_sky=pd.concat([old[["ra","dec"]],new.loc[~new.prior_nominal_neighbor,["ra","dec"]]],
                      ignore_index=True)
    addition=ext/"incremental_three.parquet"
    strict=read(work/"public/v26_matterhorn_strict_summary.json")
    if digest(addition)!=strict["sha256"]:
        raise ValueError("Changed formal three-catalogue comparison")
    extra=pd.read_parquet(addition,columns=["q",*names])
    np.testing.assert_array_equal(all_sky.loc[extra.q,["ra","dec"]].to_numpy(),extra[["ra","dec"]].to_numpy())
    eligible=pd.concat([old.rename_axis("q").reset_index(),extra],ignore_index=True)
    if eligible.q.duplicated().any() or len(extra)!=strict["eligible_new"]:
        raise ValueError("Repeated or missing spectral parent")
    return all_sky,eligible.drop(columns=["ra","dec"])


def grouped_qso(pair):
    rows=[]
    for (interval,mode),part in pair.groupby(["mag_bin","quality_mode"],observed=True):
        g=part.rename(columns={"pm_e":"ours_pm_e","pm_n":"ours_pm_n"})
        rec=dict(magnitude=str(interval),mode=mode,**stats(g))
        normalized=np.abs(g[["ours_pm_e","ours_pm_n"]].to_numpy()/g[["se_e","se_n"]].to_numpy())
        rec["coverage_1sigma"]=(normalized<=1).mean(axis=0)
        rec["coverage_2sigma"]=(normalized<=2).mean(axis=0)
        three=g.dropna(subset=["xiao_pm_e","xiao_pm_n","nsc_pm_e","nsc_pm_n"])
        rec["strict_three"]={key:stats(three.assign(ours_pm_e=three[key+"_pm_e"],
                             ours_pm_n=three[key+"_pm_n"])) for key in ("ours","xiao","nsc")}
        rows.append(rec)
    return rows


def hlc_transitions(stars):
    rows=[]
    for interval,part in stars.groupby("mag_bin", observed=True):
        before=part.ours_e.notna() & part.ours_n.notna()
        frozen=part["mode"].eq("frozen_m0")
        added=part.long_joint.fillna(False) & ~frozen
        expanded=frozen | added
        newly=~before & expanded
        lost=before & ~expanded
        if int(expanded.sum()-before.sum())!=int(newly.sum()-lost.sum()):
            raise ValueError("HLC opportunity transitions do not conserve stars")
        record=dict(magnitude=str(interval),opportunity=len(part),before=int(before.sum()),
                    expanded=int(expanded.sum()),retained_original=int((before & frozen).sum()),
                    reassigned_to_added_long=int((before & added).sum()),
                    new_m0_counterpart=int((~before & frozen).sum()),
                    previously_missing_added_long=int((~before & added).sum()),
                    lost_from_expanded=int(lost.sum()),
                    lost_with_other_finite=int((lost & part["mode"].notna()).sum()),
                    net_gain=int(expanded.sum()-before.sum()))
        record["previously_missing_delta"]=stellar_stats(part.loc[~before & added],"inc")
        rows.append(record)
    return rows


def run(base):
    work=base/"v2.6"
    closure=work/"closure/all-owners"
    binding=read(closure/"receipt.json")
    dbfile=closure/"physical.duckdb"
    if digest(dbfile)!=binding["catalogue_sha256"]:
        raise ValueError("Ground source owner receipt changed")
    olddir=base/"v2.4/joint/catalogue"
    if digest(olddir/"v22_catalogue_ownership_summary.json")!=binding["baseline"]:
        raise ValueError("Frozen catalogue changed")
    sky,parent=spectral_parent(base)
    pairing._TREE=cKDTree(coordinates(sky.ra,sky.dec))
    workers=min(24,int(os.environ["SLURM_CPUS_PER_TASK"]))
    pieces=[]
    with duckdb.connect(str(dbfile),read_only=True) as db:
        db.execute(f"ATTACH '{olddir}/catalogue.duckdb' AS frozen (READ_ONLY)")
        db.execute(f"SET threads={workers}")
        stream=db.execute("""select member_sha256 as external,ra_deg as ra,dec_deg as dec,pm_e,pm_n,se_e,se_n,
                          true as valid,'frozen_M0' as quality_mode from frozen.accepted
                          union all select member_key,ra,dec,pm_e,pm_n,se_e,se_n,unique_identity,
                          case when long_joint then 'added_long_joint' else mode end from new_states""").fetch_record_batch(200000)
        for batch in stream:
            candidates=pairing.candidates(batch.to_pandas(),.5,workers=workers)
            if len(candidates):
                pieces.append(candidates)
    raw=pd.concat(pieces,ignore_index=True)
    previous=pairing.unique(raw.loc[raw.quality_mode.eq("frozen_M0")],False)
    original=parent.merge(previous[["q"]],on="q",validate="one_to_one")
    expected=read(work/"public/v26_qso_update_summary.json")["all_reliable"]
    if len(original)!=expected:
        raise ValueError("Frozen M0 QSO denominator did not reproduce")
    current=parent.merge(pairing.unique(raw,False),on="q",validate="one_to_one")
    if current.external.duplicated().any():
        raise ValueError("Multiple spectra claim one ground solution")
    current["mag_bin"]=pd.cut(current.reference_r,[20,21,22,23],right=False,labels=["20-21","21-22","22-23"])
    pairs=closure/"private_mode_qso.parquet"
    current.to_parquet(pairs,index=False)
    hpath=closure/"private_hlc_increment.parquet"
    hlc=read(work/"public/v26_stripe82_all_owners_summary.json")
    if digest(hpath)!=hlc["private_pairs"]:
        raise ValueError("Changed all-owner stellar matches")
    h=pd.read_parquet(hpath)
    if h.identity.duplicated().any():
        raise ValueError("Repeated HLC opportunity")
    h["quality_mode"]=h["mode"].where(~h.long_joint.fillna(False),"added_long_joint")
    h["mag_bin"]=pd.cut(h.r,[20,21,22,22.5,23],right=False,labels=["20-21","21-22","22-22.5","22.5-23"])
    hrows=[]
    for (interval,mode),part in h.groupby(["mag_bin","quality_mode"],observed=True):
        hrows.append(dict(magnitude=str(interval),mode=mode,**stellar_stats(part,"inc")))
    retained_qso=int(current.q.isin(original.q).sum())
    save_json(work/"public/v26_ground_mode_validation_summary.json",dict(
        blind_qso=grouped_qso(current),spectral_parent=len(parent),m0_alone=len(original),
        combined_matches=len(current),combined_counts=current.quality_mode.value_counts().to_dict(),
        fixed_hlc_opportunities=len(h),hlc=hrows,hlc_transitions=hlc_transitions(h),
        spectral_changes=dict(retained=retained_qso,previously_missing=len(current)-retained_qso,
                              lost=len(original)-retained_qso),closure=binding["catalogue_sha256"],
        private_qso_sha256=digest(pairs),private_hlc_sha256=hlc["private_pairs"],
        scope="Final J2015.5 ground solutions jointly compete for pre-frozen spectral and HLC identities. Mode-specific populations differ; strict three-catalogue summaries use identical spectra within each cell. HLC differences include external error and shared SDSS positions."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
