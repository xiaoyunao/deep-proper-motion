"""Sky zero points of the frozen blind catalogue with updated spectral identities."""
from argparse import ArgumentParser
from pathlib import Path
import healpy as hp
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize, TwoSlopeNorm
import numpy as np
from .paper_figures_v25 import STYLE, AXES, UNIT, sky, bar, read, save


def run(summary,output,stem="P2_spectroscopic_qso_zero"):
    s=read(summary)
    output.mkdir(exist_ok=True,parents=True)
    with plt.rc_context(STYLE):
        fig,axes=plt.subplots(4,2,figsize=(7.2,9.3),layout="constrained",subplot_kw={"projection":"mollweide"})
        for j,(name,lo) in enumerate([("21_22",21),("22_23",22)]):
            cells=s["spatial"][name]
            if min(c["n"] for c in cells)<30:
                raise ValueError("Unsupported sky cell")
            ra,dec=hp.pix2ang(16,[c["pixel"] for c in cells],lonlat=True)
            for row in range(4):
                axis=row%2
                field="median" if row<2 else "nmad"
                norm=TwoSlopeNorm(0,-4,4) if row<2 else Normalize(0,12)
                points=sky(axes[row,j],ra,dec,np.array([c[field][axis] for c in cells]),
                           norm,"RdBu_r" if row<2 else "magma_r",2.)
                if row==0:
                    axes[row,j].set_title(rf"${lo}\leq r<{lo+1}$   ($N={s['statistics'][name]['n']:,}$)",pad=6)
                if j==1:
                    label="Median" if row<2 else "NMAD"
                    bar(fig,points,list(axes[row]),rf"{label} ${AXES[axis]}$ {UNIT}",
                        "both" if row<2 else "max")
        save(fig,output,stem)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("summary",type=Path);p.add_argument("output",type=Path)
    p.add_argument("--stem",default="P2_spectroscopic_qso_zero")
    a=p.parse_args()
    run(a.summary,a.output,a.stem)
