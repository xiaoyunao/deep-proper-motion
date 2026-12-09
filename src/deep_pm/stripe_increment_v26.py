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
            db.execute(f"ATTACH '{root}/catalogue/catalogue.duckdb' AS m0 (READ_ONLY)")
        for sector in sorted(set(np.floor(stars.loc[stars.eligible,"ra"]).astype(int))):
            mid=sector+.5
            local=stars.loc[abs((stars.ra-mid+180)%360-180)<.51].copy().reset_index(drop=True)
            out=db.execute("""select member_key,ra,dec,unique_identity as valid,long_joint,mode,pm_e as inc_e,pm_n as inc_n
                   from new_states where abs(((ra-?+540)%360)-180)<.51""",[mid]).fetchdf()
            keep=local.eligible&(np.floor(local.ra).astype(int)==sector)
            if all_owners:
                # HLC coordinates and ground states refer to J2015.5. Include
                # neighbours from both products before testing motion quality.
                old=db.execute("""select member_sha256 as member_key,ra_deg as ra,dec_deg as dec,
                        true as valid,false as long_joint,'frozen_m0' as mode,
                        pm_e as inc_e,pm_n as inc_n from m0.accepted
                        where abs(((ra_deg-?+540)%360)-180)<.51 and
                        dec_deg between ? and ?""",
                        [mid,local.dec.min()-.01,local.dec.max()+.01]).fetchdf()
                out=out[out.dec.between(local.dec.min()-.01,local.dec.max()+.01)]
                out=pd.concat([old,out],ignore_index=True)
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
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion", parser.parse_args().all_owners)
