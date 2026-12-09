"""Compare the official cumulative spectral QSO file with the frozen blind sample."""
import json
import os
from pathlib import Path

import duckdb
import healpy as hp
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.spatial import cKDTree

from . import footprint_qso_v24 as pairing
from .exposure_catalogues import coordinates
from .io import digest, save_json
from .paper_readout_v25 import verified


def stats(data):
    if not len(data):
        return {"n":0}
    east, north = data[["ours_pm_e","ours_pm_n"]].to_numpy().T
    radial = np.hypot(east,north)
    zero = np.median([east,north],axis=1)
    return dict(n=len(data),median=zero,nmad=1.4826*np.median(
                abs(np.stack([east,north])-zero[:,None]),axis=1),
                radial_p68=float(np.quantile(radial,.68)),above20=int((radial>20).sum()))


def read_release(path):
    with fits.open(path, memmap=True, character_as_bytes=True) as hdus:
        data = hdus["QSO_CAT"].data
        names = set(data.names)
        required = {"TARGETID","TARGET_RA","TARGET_DEC","Z","ZWARN","FLUX_R"}
        if required - names:
            raise ValueError(f"Missing spectral columns: {required - names}")
        # The official product itself encodes successful afterburner/redrock
        # identifications. Preserve available quality columns for later use.
        columns = sorted(required | (names & {"ZERR","SPECTYPE","IS_QSO_QN",
                          "IS_QSO_MGII","COADD_FIBERSTATUS","TSNR2_QSO","Z_QN","TILEID","SPECTYPE_RR","QSO_MASKBITS","QSO_MASK"}))
        # This release stores SPECTYPE as a variable-length FITS heap array.
        # Astropy 5 loses the heap/bytes context on row slices. Retain its
        # physical FITS row link; explicit numeric classifier bits are read here.
        columns=[k for k in columns if "P" not in str(hdus["QSO_CAT"].columns[k].format) and "Q" not in str(hdus["QSO_CAT"].columns[k].format)]
        if not required<=set(columns):
            raise ValueError("Required science columns need a variable-length reader")
        tables = []
        for start in range(0,len(data),200000):
            records=data[start:start+200000]
            cells = {k:np.asarray(records[k]).astype(records[k].dtype.newbyteorder("=")) for k in columns}
            cells["release_row"]=np.arange(start,start+len(records),dtype=np.int64)
            tables.append(pd.DataFrame(cells))
    return pd.concat(tables,ignore_index=True)


def run(base, path):
    if not os.environ.get("SLURM_JOB_ID"):
        raise RuntimeError("Use a Slurm allocation")
    root = base/"v2.4/joint"
    out = base/"v2.6"
    qdir=root/"assessment/qso"
    pair=qdir/"private_final_spectral_pairing.parquet"
    check=verified(pair,qdir/"v24_spectral_pairing_summary.json","private_pair_sha256")
    plan=root/"registration/private_full_coordinate_plan.json"
    entries=json.loads(plan.read_text())["cores"]
    old=pd.read_parquet(pair,columns=["ra","dec","reference_r","origin","ours_pm_e","ours_pm_n",
                                      "xiao_pm_e","nsc_pm_e"])
    checksum=digest(path)
    raw=read_release(path)
    count=len(raw)
    good=np.isfinite(raw.TARGET_RA+raw.TARGET_DEC+raw.Z)&raw.TARGET_DEC.between(-90,90)
    qc=raw.loc[good].copy()
    qc["ra"]=qc.TARGET_RA%360
    qc["dec"]=qc.TARGET_DEC
    # Most informative spectrum, then stable file order, independent of ground PM.
    if "TSNR2_QSO" in qc:
        qc=qc.sort_values("TSNR2_QSO",ascending=False,kind="stable")
    targets=qc.drop_duplicates("TARGETID").copy()
    targets["reference_r"]=np.nan
    positive=targets.FLUX_R>0
    targets.loc[positive,"reference_r"]=22.5-2.5*np.log10(targets.loc[positive,"FLUX_R"])
    xyz=coordinates(targets.ra,targets.dec)
    bound=2*np.sin(np.deg2rad(1./3600)/2)
    # Nearby distinct target IDs can be repeated targeting or genuine pairs.
    # Carry unresolved groups separately; never count them as confirmed additions.
    d,_=cKDTree(xyz).query(xyz,k=2,distance_upper_bound=bound)
    targets["isolated_target"]=~np.isfinite(d[:,1])
    targets=targets.loc[pairing.owns_spectrum(targets,entries)].copy()
    nearest,_=cKDTree(coordinates(old.ra,old.dec)).query(coordinates(targets.ra,targets.dec))
    targets["prior_nominal_neighbor"]=nearest<=bound
    new=targets.loc[targets.isolated_target & ~targets.prior_nominal_neighbor].copy().reset_index(drop=True)
    # Use the full nominal spectral comparison population to veto competing
    # matches, including targets with ambiguous external identity.
    union=pd.concat([old[["ra","dec"]],targets.loc[~targets.prior_nominal_neighbor,["ra","dec"]]],
                    ignore_index=True)
    offsets=pd.Series(np.arange(len(old),len(union)),index=targets.index[~targets.prior_nominal_neighbor])
    new["q"]=offsets.reindex(targets.index[targets.isolated_target & ~targets.prior_nominal_neighbor]).to_numpy()
    pairing._TREE=cKDTree(coordinates(union.ra,union.dec))
    workers=int(os.environ["SLURM_CPUS_PER_TASK"])
    parts=[]
    with duckdb.connect(str(root/"catalogue/catalogue.duckdb"),read_only=True) as db:
        db.execute(f"SET threads={workers}")
        sql="""SELECT src as external,ra_deg as ra,dec_deg as dec,pm_e,pm_n,se_e,se_n,
                sdss_runs,joint_span,core,TRUE AS valid FROM accepted"""
        for batch in db.execute(sql).fetch_record_batch(200000):
            part=pairing.candidates(batch.to_pandas(),.5,workers=workers)
            if len(part):
                parts.append(part)
    matched=pairing.unique(pd.concat(parts,ignore_index=True),False)
    merged=new.merge(matched.drop(columns=["ra","dec"]).rename(columns={"pm_e":"ours_pm_e","pm_n":"ours_pm_n"}),
                     how="left",on="q",validate="one_to_one")
    priv=out/"private_spectra"
    priv.mkdir(exist_ok=True,parents=True)
    targets.to_parquet(priv/"matterhorn_nominal.parquet",index=False)
    merged.to_parquet(priv/"incremental_matched.parquet",index=False)
    previous=old.loc[old.ours_pm_e.notna()].copy()
    added=merged.loc[merged.ours_pm_e.notna()].copy()
    # Flag historical matches if the expanded sky catalogue creates a competitor.
    # Re-run the same source lookup for every object rather than blindly appending.
    retained=old.rename_axis("q").reset_index().merge(matched[["q","pm_e","pm_n"]],how="inner",on="q")
    retained["ours_pm_e"]=retained.pm_e
    retained["ours_pm_n"]=retained.pm_n
    all_matched=pd.concat([retained,added],ignore_index=True)
    sky=hp.ang2pix(16,all_matched.ra.to_numpy(),all_matched.dec.to_numpy(),lonlat=True)
    all_matched=all_matched.assign(pixel=sky)
    slices={"all":np.ones(len(all_matched),bool),"21_22":all_matched.reference_r.between(21,22,inclusive="left"),
            "22_23":all_matched.reference_r.between(22,23,inclusive="left")}
    summary=dict(input_release=path.name,sha256=checksum,old_pair_sha256=check["private_pair_sha256"],
        official_rows=count,finite_sky_redshift_rows=len(qc),unique_target_ids=len(xyz),
        nominal_unique_targets=len(targets),old_archive_rows=check["spectroscopic_archive_rows"],
        nominal_old_rows=len(old),isolated_new_nominal=len(new),
        new_r_gt21=int((new.reference_r>21).sum()),new_r_gt22=int((new.reference_r>22).sum()),
        nominal_with_prior_neighbor=int(targets.prior_nominal_neighbor.sum()),
        new_without_prior_neighbor_but_crowded=int((~targets.isolated_target & ~targets.prior_nominal_neighbor).sum()),
        original_reliable=len(previous),original_strict_three=check["strict_three_catalogue"],
        revalidated_old=len(retained),new_reliable_matches=len(added),all_reliable=len(all_matched),
        new_matches_r_gt21=int((added.reference_r>21).sum()),new_matches_r_gt22=int((added.reference_r>22).sum()),
        spectra_origin_counts=old.origin.value_counts().to_dict(),
        footprint="Identical registered nominal footprint. Old union is frozen within this footprint.",
        sky="NSIDE 16 RING, cells with N>=30. r from frozen spectra or new LS observed FLUX_R.",
        statistics={k:stats(all_matched.loc[m]) for k,m in slices.items()},
        spatial={k:[dict(pixel=int(px),**stats(df)) for px,df in all_matched.loc[m].groupby("pixel") if len(df)>=30]
                 for k,m in slices.items()},job=os.environ["SLURM_JOB_ID"])
    save_json(out/"public/v26_qso_update_summary.json",summary)


if __name__=="__main__":
    import sys
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",Path(sys.argv[1]))
