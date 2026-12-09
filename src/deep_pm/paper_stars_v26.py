"""Same-star PM comparisons at native catalogue magnitudes."""
import argparse
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np
from .paper_figures_v25 import AXES, STYLE, UNIT, read, save


def plot(stripe, gps, output):
    sources = []
    for path, pops in [(stripe, [("original","S82 HLC, M0"),("new_long","S82 HLC, added long-baseline")]),
                       (gps, [("blind_common","GPS1+, M0")])]:
        if path is None:
            continue
        data = read(path)
        for key, label in pops:
            p = data["populations"][key]
            if p["dark"] and max(p["in_plot"]) > 0:
                sources.append((label, p, np.asarray(data["edges"])))
    if not sources:
        raise ValueError("No populated external comparison")
    output.mkdir(parents=True, exist_ok=True)
    with plt.rc_context(STYLE):
        n=len(sources)
        fig,grid=plt.subplots(2*n,2,squeeze=False,figsize=(6.8,4.4*n+.5),
                              gridspec_kw={"height_ratios":[2.4,1]*n},layout="constrained")
        peak=max(np.max(p[field]) for _,p,_ in sources for field in ("counts","residual_counts"))
        norm=LogNorm(1,max(2,peak))
        for row,(label,p,edges) in enumerate(sources):
            for axis in range(2):
                main,delta=grid[2*row:2*row+2,axis]
                for ax,field in ((main,"counts"),(delta,"residual_counts")):
                    hist=np.asarray(p[field][axis])
                    if field=="counts" and hist.sum()!=p["in_plot"][axis]:
                        raise ValueError("Stellar density does not conserve in-range pairs")
                    im=ax.pcolormesh(edges,edges,np.ma.masked_equal(hist.T,0),cmap="Spectral_r",
                                     norm=norm,rasterized=True)
                    ax.set_xlim(edges[0],edges[-1])
                main.set_ylim(edges[0],edges[-1])
                main.plot(edges[[0,-1]],edges[[0,-1]],lw=.8,ls="--",color="black")
                main.set_title(f"{label}   ${AXES[axis]}$   $N={p['dark']:,}$")
                main.set_ylabel("External PM "+UNIT)
                main.tick_params(labelbottom=False)
                delta.axhline(0,lw=.8,ls="--",color="black")
                trend=np.asarray(p["trends"][axis])
                if len(trend):
                    delta.errorbar(trend[:,0],trend[:,1],yerr=trend[:,2],fmt="^",ms=3,
                                   color="firebrick",ecolor="black",elinewidth=.6,zorder=4)
                delta.set_ylim(-25,25)
                delta.set_ylabel(r"$\Delta\mu$ "+UNIT)
                delta.set_xlabel("This work "+UNIT)
        fig.colorbar(im,ax=grid.ravel().tolist(),orientation="horizontal",shrink=.77,
                     pad=.035,label=r"Matched stars per (1 mas yr$^{-1}$)$^2$ bin")
        save(fig,output,"P4_stellar_motion")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--stripe",type=Path)
    p.add_argument("--gps",type=Path)
    a=p.parse_args()
    plot(a.stripe,a.gps,a.output)
