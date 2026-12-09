"""Fixed HLC opportunity denominator across the complete Stripe 82 increment."""
import os
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd

from .exposure_catalogues import inside
from .incremental_s82_v25 import exit_evidence
from .io import digest, save_json
from .paper_readout_v25 import verified
from .reference_visits_v26 import read
from .stripe82_comparison_v24 import binomial, pair, stats


def index_stripe(db, stars):
    """Read each full-footprint catalogue once, including the HLC edge margin."""
    lo = float(stars.dec.min()) - .01
    hi = float(stars.dec.max()) + .01
    db.execute("""CREATE TEMP TABLE stripe AS
        SELECT *,floor(ra)::INTEGER % 360 AS sector FROM (
            SELECT member_key,ra,dec,unique_identity AS valid,long_joint,mode,
                   pm_e AS inc_e,pm_n AS inc_n
            FROM new_states WHERE dec BETWEEN ? AND ?
            UNION ALL
            SELECT member_sha256,ra_deg,dec_deg,true,false,'frozen_m0',pm_e,pm_n
            FROM m0.accepted WHERE dec_deg BETWEEN ? AND ?
        ) ORDER BY sector""", [lo,hi,lo,hi])


def stripe_candidates(db, sector, local):
    # Preserve the original circular RA window and exact sector-specific
    # declination limits. The sorted integer sectors only prune input pages.
    sector = int(sector)
    return db.execute("""SELECT * EXCLUDE(sector) FROM stripe
        WHERE sector IN (?,?,?) AND abs(((ra-?+540)%360)-180)<.51
        AND dec BETWEEN ? AND ?""",
        [(sector-1)%360,sector,(sector+1)%360,sector+.5,
         local.dec.min()-.01,local.dec.max()+.01]).fetchdf()


def run(base, all_owners=False):
    work=base/"v2.6"
    root=base/"v2.4/joint"
    inputs=root/"assessment/s82/private_pairs.parquet"
    receipt=verified(inputs,inputs.with_name("v24_stripe82_comparison_summary.json"),"pair_sha256")
    entries=read(root/"registration/private_full_coordinate_plan.json")["cores"]
    names={p.stem for p in (base/"v2.5/private_s82_exit").glob("*.parquet")}
    entries=[e for e in entries if e["core"] in names]
    if len(entries)!=397:
        raise ValueError("Missing S82 opportunity registration")
    exits=exit_evidence(base/"v2.5",entries,receipt["pair_sha256"])
    stars=pd.read_parquet(inputs,columns=["identity","r","ra","dec","ours_e","ours_n","pm_e","pm_n","in_nominal","time_opportunity"])
    if stars.identity.duplicated().any():
        raise ValueError("Duplicated HLC identity")
    stars["eligible"]=False
    for e in entries:
        stars.loc[inside(stars.ra,stars.dec,e["spec"])&stars.in_nominal&stars.time_opportunity,"eligible"]=True
    scope = "all-owners" if all_owners else "s82"
    closed=work/"closure"/scope/"physical.duckdb"
    if digest(closed)!=read(closed.with_name("receipt.json"))["catalogue_sha256"]:
        raise ValueError("Changed before independent stellar comparison")
    chunks=[]
    with duckdb.connect(str(closed),read_only=True) as db:
        if all_owners:
            db.execute("SET threads="+os.environ["SLURM_CPUS_PER_TASK"])
            db.execute("SET memory_limit='12GB'")
            db.execute("SET temp_directory=?", [os.environ["TMPDIR"]])
            db.execute(f"ATTACH '{root}/catalogue/catalogue.duckdb' AS m0 (READ_ONLY)")
            index_stripe(db, stars)
        for sector in sorted(set(np.floor(stars.loc[stars.eligible,"ra"]).astype(int))):
            mid=sector+.5
            local=stars.loc[abs((stars.ra-mid+180)%360-180)<.51].copy().reset_index(drop=True)
            keep=local.eligible&(np.floor(local.ra).astype(int)==sector)
            if all_owners:
                out=stripe_candidates(db,sector,local)
            else:
                out=db.execute("""select member_key,ra,dec,unique_identity as valid,long_joint,mode,
                        pm_e as inc_e,pm_n as inc_n from new_states
                        where abs(((ra-?+540)%360)-180)<.51""",[mid]).fetchdf()
            found,idx=pair(local,out)
            local.loc[found,["inc_e","inc_n"]]=out.iloc[idx][["inc_e","inc_n"]].to_numpy()
            local["long_joint"]=False
            local.loc[found,"long_joint"]=out.iloc[idx].long_joint.to_numpy()
            local.loc[found,"mode"]=out.iloc[idx]["mode"].to_numpy()
            if all_owners:
                local["ground_member"]=pd.Series(None,index=local.index,dtype=object)
                local.loc[found,"ground_member"]=out.iloc[idx].member_key.to_numpy()
            shifted=out.copy();shifted["ra"]=(shifted.ra+7/3600)%360
            matched,_=pair(local,shifted)
            local["shifted"]=False;local.loc[matched,"shifted"]=True
            chunks.append(local.loc[keep])
    result=pd.concat(chunks,ignore_index=True).merge(exits,how="left",on="identity",validate="one_to_one")
    if len(result)!=int(stars.eligible.sum()) or result.identity.duplicated().any():
        raise ValueError("Changed fixed stellar denominator")
    if all_owners and result.ground_member.dropna().duplicated().any():
        raise ValueError("The same joint-catalogue member matched multiple HLC stars")
    dest=closed.parent/"private_hlc_increment.parquet"
    result.to_parquet(dest,index=False)
    bins={}
    for lo,hi in [(20,21),(21,22),(22,22.5),(22.5,23)]:
        p=result[result.r.between(lo,hi,inclusive="left")]
        old=p[p.ours_e.notna()]
        new=p[p.inc_e.notna() & (p["mode"].ne("frozen_m0") if all_owners else p.ours_e.isna())]
        used=new[new.long_joint]
        retained=int(p["mode"].eq("frozen_m0").sum()) if all_owners else len(old)
        bins[str(lo)]=dict(parent=len(p),before=binomial(len(old),len(p)),retained_original=retained,
            expanded_long=binomial(retained+len(used),len(p)),
            any_new=len(new),mode_new=new["mode"].value_counts().to_dict(),new_long_joint=len(used),
            shifted_any=int(p.shifted.sum()),shifted_previously_missing=int((p.shifted&p.ours_e.isna()).sum()),old_minus_hlc=stats(old,"ours"),new_minus_hlc=stats(used,"inc"),
            exit_states_recovered=used.status.value_counts(dropna=True).to_dict())
    name = "v26_stripe82_all_owners_summary.json" if all_owners else "v26_stripe82_final_summary.json"
    save_json(work/"public"/name,dict(bins=bins,cores=len(entries),identity_scope=scope,hlc=receipt["pair_sha256"],
        private_pairs=digest(dest),scope=("Fixed HLC denominator; original M0 and closed incremental sources jointly compete." if all_owners else
               "Fixed HLC denominator; original match is frozen, added sources compete at previously unmatched stars.") +
               " Ground catalogues share SDSS epochs; difference widths include their covariance."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all-owners", action="store_true")
    parser.add_argument("--paper-bins", action="store_true",
                        help="Also export signed S82 PM-density and magnitude statistics")
    args = parser.parse_args()
    base = Path(os.environ["PSCRATCH"])/"deep-proper-motion"
    run(base, args.all_owners)
    if args.paper_bins:
        from . import star_density_v26, stellar_magnitude_v26
        star_density_v26.run(base, "s82", args.all_owners)
        stellar_magnitude_v26.run(base, args.all_owners)
