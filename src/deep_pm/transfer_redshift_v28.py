"""Recover cached formal redshifts for the fixed transfer sample by unique spectral position."""
from pathlib import Path
import os
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from .exposure_catalogues import coordinates
from .io import digest,read_summary,save_json
from .mode_validation_v26 import spectral_parent


def run(b):
    w=b/"v2.8/residuals"
    fixed=w/"private_qso_galaxy_transfer.parquet"
    f=pd.read_parquet(fixed)
    parent,_=spectral_parent(b)
    old=b/"v2.7/main-production/closure/private_spectra.parquet"
    ix=pd.read_parquet(old,columns=["q","external"],filters=[("external","in",f.source.unique().tolist())])
    sky=parent.iloc[ix.q.to_numpy()][["ra","dec"]].copy()
    nominal=b/"v2.6/private_spectra/matterhorn_nominal.parquet"
    mh=pd.read_parquet(nominal,columns=["ra","dec","Z","isolated_target"])
    u=coordinates(sky.ra,sky.dec)
    v=coordinates(mh.ra,mh.dec)
    d,j=cKDTree(v).query(u,k=2)
    sep=np.rad2deg(2*np.arcsin(np.minimum(1,d/2)))*3600
    valid=(sep[:,0]<=.5)&((sep[:,1]-sep[:,0])>.3)&mh.isolated_target.to_numpy()[j[:,0]]
    match=pd.DataFrame(dict(source=ix.external.to_numpy(),index=j[:,0],z=mh.Z.to_numpy()[j[:,0]]))
    match=match.loc[valid]
    matched=match.loc[~match["index"].duplicated(keep=False)].set_index("source")
    z=f.source.map(matched.z)
    if np.any((f.redshift-z).abs().gt(.001)):
        raise ValueError("Incompatible published redshift on unchanged spectroscopic identity")
    f["z"]=f.redshift.fillna(z)
    table=[]
    for kind,g in f.groupby("kind"):
        for bin_,group in g.groupby(pd.cut(g.z,[-np.inf,1,2,np.inf],right=False),observed=True):
            q=group.groupby("source")[["delta_parallel","delta_perpendicular"]].median()
            table.append(dict(kind=kind,z=str(bin_),qsos=len(q),nights=group.night.nunique(),groups=group.group.nunique(),
                              median_mas=q.median().tolist()))
    save_json(w/"redshift_transfer.json",dict(transfer=digest(w/"qso_galaxy_transfer.json"),spectra_sha=digest(nominal),
              fixed_unique=f.source.nunique(),with_Z_after=f.loc[f.z.notna()].source.nunique(),
              with_incremental_Z=f.loc[f.redshift.notna()].source.nunique(),rows=table,
              scope="Fixed QSO identities. Only isolated formal Matterhorn spectra with a unique nominal position within 0.5 arcsec and a runner-up gap >0.3 arcsec. No additional centroid or PM fits."))


if __name__=="__main__":
    if not os.environ.get("SLURM_JOB_ID"): raise SystemExit("Use NERSC Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
