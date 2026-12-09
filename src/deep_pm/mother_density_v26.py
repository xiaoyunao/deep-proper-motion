"""Read a closed physical-source union on the exact v2.4 time/reference mask."""
import os
from pathlib import Path

import healpy as hp
import numpy as np

from .footprint_counts_v25 import BINS, inside, support_mask
from .galaxy_map_v26 import area, NSIDE
from .io import digest, save_json
from .mother_catalogue_v26 import open_mother

MODES = ["frozen_recommended","added_long_joint","other_joint","sdss_only","nsc_only"]


def area_pixels(ra,dec):
    """Use the same quadrature point as the supported area of the containing cell."""
    x=np.floor(np.mod(ra,360)*BINS)
    y=np.clip(np.floor((dec+90)*BINS),0,180*BINS-1)
    return hp.ang2pix(NSIDE,(x+.5)/BINS,(y+.5)/BINS-90,lonlat=True)


def run(base):
    stage=base/"v2.6"
    root=base/"v2.4/joint"
    native=area(root)
    mask,_=support_mask(root)
    bins=np.zeros((len(MODES),len(native)),dtype=np.int64)
    total=np.zeros(len(MODES),dtype=np.int64)
    recommended=np.zeros(len(native),dtype=np.int64)
    all_recommended=0
    with open_mother(base,"all-owners") as db:
        db.execute("SET threads=4")
        db.execute("SET memory_limit='8GB'")
        stream=db.execute("""SELECT ra,dec,CASE WHEN original_recommended THEN 0
                        WHEN incremental_long_joint THEN 1 WHEN starts_with(mode,'joint_') THEN 2
                        WHEN mode='sdss_only' THEN 3 WHEN mode='nsc_only' THEN 4 END AS cls,recommended_long_joint
                        FROM ground""").fetch_record_batch(200000)
        for batch in stream:
            if batch.column(2).null_count:
                raise ValueError("Unknown PM solution mode")
            ra,dec,cls,long_joint=[c.to_numpy(zero_copy_only=False) for c in batch.columns]
            take=inside(mask,ra,dec)
            if not np.isfinite(ra+dec).all():
                raise ValueError("Non-finite closed physical-source position")
            pix=area_pixels(ra[take],dec[take])
            all_recommended+=int(long_joint.sum())
            recommended+=np.bincount(pix[long_joint[take]],minlength=len(native))
            total+=np.bincount(cls,minlength=len(MODES))
            bins+=np.bincount(cls[take]*len(native)+pix,minlength=bins.size).reshape(bins.shape)
    if np.any(bins[:,native<=0]) or np.any(recommended[native<=0]):
        raise ValueError("Sources assigned to a HEALPix without their measured grid area")
    if total[0]!=85860706 or int(bins[0].sum())!=85209477:
        raise ValueError("Frozen ground catalogue failed the same-footprint count")
    save_json(stage/"public/v26_physical_density_summary.json",dict(
        nside=NSIDE,modes=MODES,all_owned=total,within_mask=bins.sum(axis=1),
        recommended_long_joint=dict(all_owned=all_recommended,within_mask=int(recommended.sum()),
            definition="Joint survey, at least 3 measurements, span >= 5 yr, max axial formal error <= 10 mas/yr, normalized residual P68 <= 3; unique finite states. Selection does not use morphology. Individual identity and population zero point remain conditional."),
        rows=[dict(pixel=int(i),supported_deg2=a,counts=bins[:,i],recommended_long_joint=int(recommended[i])) for i,a in enumerate(native) if a>0],
        ground_receipt=digest(stage/"closure/all-owners/receipt.json"),
        frame="Select at true J2015.5 positions on the exact 0.025 degree reference/time mask. Density numerator and area both assigned at the same quadrature cell center; unique finite ground PM. Rows without a finite PM stay in the association ledger."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm for the source catalogue")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
