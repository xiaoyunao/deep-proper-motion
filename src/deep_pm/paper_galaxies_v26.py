"""Plot all four components of the independent-galaxy sky test."""
import argparse
from pathlib import Path
import healpy as hp
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize, TwoSlopeNorm
import numpy as np
from .paper_figures_v25 import AXES, STYLE, UNIT, bar, read, save, sky


def plot(source,output):
    data=read(source)
    cells=[c for c in data["cells"] if c["n"]>=data["min_n"]]
    if not cells:
        raise ValueError("No cells with independent galaxy support")
    ra,dec=hp.pix2ang(data["nside"],[c["pixel"] for c in cells],lonlat=True)
    with plt.rc_context(STYLE):
        fig,axes=plt.subplots(2,2,figsize=(7.2,4.9),subplot_kw={"projection":"mollweide"},layout="constrained")
        for i,key in enumerate(["median","nmad"]):
            values=np.array([c[key] for c in cells])
            limit=max(.1,np.ceil(np.quantile(abs(values),.98)*2)/2)
            norm=TwoSlopeNorm(0,-limit,limit) if i==0 else Normalize(0,limit)
            for j in range(2):
                points=sky(axes[i,j],ra,dec,values[:,j],norm,"RdBu_r" if i==0 else "magma_r",2.0)
                axes[i,j].set_title(rf"$ {AXES[j]} $",pad=5)
            bar(fig,points,list(axes[i]),("Median " if i==0 else "NMAD ")+UNIT,"both" if i==0 else "max")
        output.mkdir(exist_ok=True,parents=True)
        save(fig,output,"P1_held_galaxies_full")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    plot(a.source,a.output)
