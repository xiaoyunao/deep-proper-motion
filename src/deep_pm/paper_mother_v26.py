"""Sky density of the retained M0 catalogue and morphology-independent extra solutions."""
import argparse
from pathlib import Path

import healpy as hp
from matplotlib.colors import LogNorm
import matplotlib.pyplot as plt
import numpy as np

from .paper_figures_v25 import STYLE, bar, read, save, sky


def plot(source, out):
    data=read(source)
    rows=data["rows"]
    area=np.asarray([r["supported_deg2"] for r in rows])
    counts=np.array([r["counts"] for r in rows],dtype=np.int64).T
    if not np.array_equal(counts.sum(axis=1),data["within_mask"]):
        raise ValueError("Map does not conserve physical identities")
    selected=np.asarray([r["recommended_long_joint"] for r in rows],dtype=np.int64)
    if selected.sum()!=data["recommended_long_joint"]["within_mask"] or np.any(selected>counts.sum(axis=0)):
        raise ValueError("Quality mask does not reproduce its full-footprint count")
    ra,dec=hp.pix2ang(data["nside"],[r["pixel"] for r in rows],lonlat=True)
    out.mkdir(parents=True,exist_ok=True)
    with plt.rc_context(STYLE):
        fig,axes=plt.subplots(2,2,figsize=(12.0,7.0),subplot_kw={"projection":"mollweide"},
                             layout="constrained")
        panels=[("All finite PM",counts.sum(axis=0)),("Joint long-baseline selection",selected),
                ("Original M0",counts[0]),("Added long-baseline solutions",counts[1])]
        for ax,(title,ct) in zip(axes.flat,panels):
            support=ct>0
            points=sky(ax,ra[support],dec[support],ct[support]/area[support],
                       LogNorm(10,100000),"viridis",2)
            ax.set_title(f"{title}   $N={int(ct.sum()):,}$")
        bar(fig,points,list(axes.flat),r"Sources per supported deg$^2$","both")
        save(fig,out,"P6_physical_source_density")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    plot(a.source,a.output)
