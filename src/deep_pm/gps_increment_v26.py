"""Fixed GPS1+ external opportunity and ordinary-field blind recovery."""
from concurrent.futures import ProcessPoolExecutor
import os
from pathlib import Path

import duckdb
import healpy as hp
import numpy as np
import pandas as pd

from .exposure_catalogues import coordinates, inside as in_origin
from .footprint_counts_v25 import inside, support_mask
from .gps1_comparison_v26 import HALO, RADIUS, at2010
from .increment_closure_v26 import run as close
from .incremental_catalogue_v26 import one, registry
from .io import digest, save_json
from .reference_visits_v26 import read
from .spectroscopic_update_v26 import stats
from .stripe82_comparison_v24 import binomial, pair


def run(base, workers):
    root=base/"v2.4/joint"
    work=base/"v2.6"
    folder=work/"private_gps1_verified"
    entries,_=registry(root)
    fields={f[0]:f[1:] for f in read(folder/"registration.json")["fields"]}
    stripe={p.stem for p in (base/"v2.5/private_s82_exit").glob("*.parquet")}
    indices=[i for i,e in enumerate(entries) if e["core"] in fields and e["core"] not in stripe]
    names={entries[i]["core"] for i in indices}
    if not indices:
        raise ValueError("No registered ordinary sightlines")
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for _ in pool.map(one,[(base,i) for i in indices]):
            pass
    # All regions are selected before opening the external source tables.
    close(base,"gps-ordinary",registered=names)
    closed=work/"closure/gps-ordinary/physical.duckdb"
    mask,_=support_mask(root)
    rows=[]
    completed=0
    with duckdb.connect(str(closed),read_only=True) as db:
        db.execute(f"ATTACH '{root}/catalogue/catalogue.duckdb' AS m0 (READ_ONLY)")
        for i in indices:
            e=entries[i]
            name=e["core"]
            centre=fields[name]
            raw=folder/(name+".parquet")
            if not raw.exists():
                continue
            if digest(raw)!=read(raw.with_suffix(".json"))["sha256"]:
                raise ValueError("Changed external opportunity")
            g=pd.read_parquet(raw).rename(columns={"RA_ICRS":"ra","DE_ICRS":"dec"})
            vec=hp.ang2vec(*centre,lonlat=True)
            inner=(coordinates(g.ra,g.dec)@vec>=np.cos(np.deg2rad(RADIUS)))
            inner &= in_origin(g.ra,g.dec,e["spec"],halo=-.005)&inside(mask,g.ra,g.dec)
            p128=hp.query_disc(128,vec,np.deg2rad(RADIUS+2*HALO),inclusive=True)
            p16=hp.query_disc(16,vec,np.deg2rad(RADIUS+2*HALO),inclusive=True,nest=True)
            old=db.execute("select cast(src as varchar) as id,ra_deg as ra,dec_deg as dec,pm_e,pm_n from m0.accepted where pixel128 in (select unnest(?))",[p128.tolist()]).fetchdf()
            old["valid"]=True
            old["kind"]="original"
            inc=db.execute("select member_key as id,ra,dec,pm_e,pm_n,unique_identity as valid,long_joint from new_states where pixel in (select unnest(?))",[p16.tolist()]).fetchdf()
            inc["kind"]=np.where(inc.long_joint,"long_increment","other_increment")
            ground=pd.concat([old,inc],ignore_index=True)
            ground["ra"],ground["dec"]=at2010(ground)
            ix,j,status=pair(g,ground,diagnostics=True)
            oi,_=pair(g,ground.iloc[:len(old)])
            g["original_only_test"]=False
            g.loc[g.index[oi],"original_only_test"]=True
            g["status"]=status
            g["kind"]="absent"
            g.loc[g.index[ix],"kind"]=ground.iloc[j].kind.to_numpy()
            g["source_key"]=pd.Series(None,index=g.index,dtype="object")
            g.loc[g.index[ix],"source_key"]=ground.iloc[j].id.to_numpy()
            for ours,external in [("pm_e","pmxRA"),("pm_n","pmxDE")]:
                g["ours_"+ours]=np.nan
                g.loc[g.index[ix],"ours_"+ours]=ground.iloc[j][ours].to_numpy()-g.iloc[ix][external].to_numpy()
            offset=g.copy()
            offset["dec"]+=7/3600.
            ii,_=pair(offset,ground)
            g["shifted"]=False
            g.loc[g.index[ii],"shifted"]=True
            completed+=1
            g["core"]=name
            g["cone_density"]=len(g)/(np.pi*(RADIUS+HALO)**2)
            meta=pd.read_csv(Path(e["source"])/"detections.csv",usecols=["survey","exposure_id","instrument","fwhm"],low_memory=False)
            late=meta.loc[meta.survey.eq("NSC")]
            run_count=meta.loc[meta.survey.eq("SDSS"),"exposure_id"].nunique()
            g["run_class"]="none" if not run_count else ("single" if run_count==1 else "multiple")
            g["instrument"]="+".join(sorted(set(late.instrument.dropna().astype(str))))
            seeing=pd.to_numeric(late.fwhm,errors="coerce")
            g["seeing"]=seeing[seeing.between(.1,15)].median()
            rows.append(g.loc[inner])
    sample=pd.concat(rows,ignore_index=True)
    # Keep a physical parent once if two registered core geometries overlap.
    # Conflicting matches in overlapped regions are not eligible as a recovery.
    overlap=sample[sample.objID.duplicated(keep=False)]
    disagreement=overlap.groupby("objID").source_key.nunique(dropna=False)
    sample=sample.drop_duplicates("objID",keep="first").copy()
    sample.loc[sample.objID.isin(disagreement[disagreement>1].index),"kind"]="competing"
    duplicate=sample.source_key.notna() & sample.source_key.duplicated(keep=False)
    sample.loc[duplicate,"kind"]="competing"
    sample["crowding"]=pd.cut(sample.cone_density,[0,5000,15000,np.inf],right=False)
    sample["seeing_bin"]=pd.cut(sample.seeing,[0,1.2,1.6,2,np.inf],right=False)
    bins={}
    for lo,hi in [(20,21),(21,22),(22,22.5)]:
        targets=sample[sample.rmag.between(lo,hi,inclusive="left")]
        for strat in ("all","run_class","instrument","seeing_bin","crowding"):
            groups=[("all",targets)] if strat=="all" else targets.groupby(strat,observed=True)
            for label,t in groups:
                if not len(t):
                    continue
                recovered=t.kind.isin(["original","long_increment"])
                row=dict(eligible=len(t),origins=t.core.nunique(),original_alone=int(t.original_only_test.sum()),
                         retained_original_or_long_increment=binomial(recovered.sum(),len(t)),
                         shifted_all=int(t.shifted.sum()),counts=t.kind.value_counts().to_dict())
                good=t.e_pmxRA.gt(0)&t.e_pmxDE.gt(0)
                row["difference_to_gps1"]={k:stats(v.dropna(subset=["ours_pm_e","ours_pm_n"]))
                    for k,v in t[good&t.kind.isin(["original","long_increment","other_increment"])].groupby("kind")}
                bins[f"{lo}-{hi}/{strat}/{label}"]=row
    save_json(work/"public/v26_gps_ordinary_recovery_summary.json",dict(
        registered=len(indices),readable_cones=completed,overlapping_parents=overlap.objID.nunique(),unique_opportunities=len(sample),bins=bins,
        scope="GPS1+ native PS1 r in the frozen reference/time mask, inside a registered ordinary cone and 0.005 degree inside its origin. All finite candidates compete with all M0 states at J2010 before the validity cut. Rates conditional on GPS1+ coverage. Seeing, density, instruments and run count characterize the origin or cone; no inference of image completeness. Shifted comparison is 7 arcsec north.",
        ground_input=read(closed.with_name("receipt.json"))["catalogue_sha256"]))


if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workers",type=int)
    args=parser.parse_args()
    if not os.getenv("SLURM_JOB_ID") or not 1<=args.workers<=int(os.environ["SLURM_CPUS_PER_TASK"]):
        parser.error("Use allocated NERSC CPUs")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",args.workers)
