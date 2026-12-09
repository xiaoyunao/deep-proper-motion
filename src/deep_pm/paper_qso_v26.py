"""Sky zero points of the frozen blind catalogue with updated spectral identities."""
from argparse import ArgumentParser
from pathlib import Path
import healpy as hp
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np
from .paper_figures_v25 import STYLE, AXES, UNIT, sky, bar, read, save


def run(summary,output):
    s=read(summary)
    output.mkdir(exist_ok=True,parents=True)
    with plt.rc_context(STYLE):
        fig,axes=plt.subplots(2,2,figsize=(7.2,4.85),layout="constrained",subplot_kw={"projection":"mollweide"})
        for j,(name,lo) in enumerate([("21_22",21),("22_23",22)]):
            cells=s["spatial"][name]
            if min(c["n"] for c in cells)<30:
                raise ValueError("Unsupported sky cell")
            ra,dec=hp.pix2ang(16,[c["pixel"] for c in cells],lonlat=True)
            for axis in range(2):
                plot=sky(axes[axis,j],ra,dec,np.array([c["median"][axis] for c in cells]),
                         TwoSlopeNorm(0,-4,4),"RdBu_r",2.)
                if not axis:
                    axes[axis,j].set_title(rf"${lo}\leq r<{lo+1}$   ($N={s['statistics'][name]['n']:,}$)",pad=6)
        for k in range(2):
            bar(fig,plot,list(axes[k]),rf"Median ${AXES[k]}$ {UNIT}","both")
        save(fig,output,"P2_spectroscopic_qso_zero")


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("summary",type=Path);p.add_argument("output",type=Path)
    a=p.parse_args()
    run(a.summary,a.output)
