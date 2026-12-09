"""Read independent Gaia properties only after ground-only challenge tracks are frozen."""
import os
from pathlib import Path

import numpy as np
import pandas as pd

from .exposure_catalogues import coordinates
from .io import digest, save_json
from .reference_visits_v26 import read
from .stripe82_comparison_v24 import binomial


def run(base):
    work=base/"v2.6"
    proof=work/"public/v26_motion_challenge_summary.json"
    outcomes=pd.read_parquet(work/"private_motion/challenge.parquet")
    expected=sum(x["frozen"] for x in read(proof)["bins"])
    if len(outcomes)!=expected or outcomes.frozen_source.duplicated().any():
        raise ValueError("Frozen challenge IDs or field counts need reconciliation")
    data=[]
    for root in sorted((base/"v0.2-challenge").iterdir()):
        targets=root/"validation/challenge_targets.csv"
        if not targets.exists():
            continue
        old=read(root/"run_manifest.json")["stages"]["prepare-challenge"][-1]["outputs"]
        if digest(targets)!=old["validation/challenge_targets.csv"]:
            raise ValueError("Challenge targets changed")
        for r in pd.read_csv(targets,dtype={"source_id":str}).itertuples():
            f=root/r.region/"validation/gaia.csv"
            if not f.exists():
                continue
            g=pd.read_csv(f,dtype={"source_id":str})
            source=g.loc[g.source_id==r.source_id]
            if len(source)!=1:
                continue
            star=source.iloc[0]
            others=g.loc[g.source_id.ne(r.source_id)].dropna(subset=["ra","dec"])
            sep=np.inf
            if len(others):
                xyz=coordinates(others.ra,others.dec)
                target=coordinates([star.ra],[star.dec])[0]
                sep=2*np.arcsin(np.clip(np.linalg.norm(xyz-target,axis=1).min()/2,0.,1.))*180*3600/np.pi
            data.append(dict(frozen_source=r.source_id,speed=np.hypot(star.pmra,star.pmdec),
                        gmag=star.phot_g_mean_mag,parallax_dr3=star.parallax,near_arcsec=sep))
    x=outcomes.merge(pd.DataFrame(data),how="left",on="frozen_source",validate="one_to_one")
    x["speed_bin"]=pd.cut(x.speed,[0,50,100,300,1000,np.inf],right=False,
                         labels=["0-50","50-100","100-300","300-1000","1000+"])
    x["brightness"]=np.select([x.gmag.lt(18),x.gmag.ge(18)],["G<18","G>=18"],default="missing")
    x["neighbour"]=np.select([x.near_arcsec.lt(5),x.near_arcsec.ge(5)],["<5 arcsec",">=5 arcsec"],default="missing")
    x["parallax_bin"]=np.select([x.parallax_dr3.gt(10),x.parallax_dr3.le(10)],
                               [">10 mas","<=10 mas"],default="missing")
    rows=[]
    for split,g in x.groupby("split"):
        for key in ["speed_bin","brightness","neighbour","parallax_bin"]:
            for name,part in g.groupby(key,observed=False):
                available=part[part.motion.notna()]
                rows.append(dict(split=split,axis=key,group=str(name),parent=len(part),eligible=len(available),
                                 static=binomial(int(available.static.sum()),len(available)),
                                 motion=binomial(int(available.rescue.sum()),len(available)),
                                 seed_limit=int(part.seed_limit.fillna(False).sum())))
    save_json(work/"public/v26_motion_truth_bins_summary.json",dict(parent=len(x),
              with_target_properties=int(x.speed.notna().sum()),bins=rows,challenge=digest(proof),
              scope="Unique preselected DR3 targets. Nearest other DR3 source at its catalogue epoch; the G-band neighbour limit is conditional on the Gaia archive. A large parallax is a diagnostic of limits of linear PM. Photometry, neighbour distances and truth PM entered only after ground association."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
