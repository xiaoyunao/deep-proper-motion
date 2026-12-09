"""Same-star PM comparisons at native catalogue magnitudes."""
import argparse
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np
from .paper_figures_v25 import AXES, STYLE, UNIT, read, save


def plot(stripe, gps, output):
    sources = []
    for path, pops in [(stripe, [("original","S82 HLC, M0"),("new_long","S82 HLC, recovered")]),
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
        fig,grid=plt.subplots(2,len(sources),squeeze=False,figsize=(2.75*len(sources),5.3),
                              layout="constrained",sharex=True,sharey=True)
        norm=LogNorm(1,max(2,max(np.max(p["counts"]) for _,p,_ in sources)))
        for col,(label,p,edges) in enumerate(sources):
            for axis,ax in enumerate(grid[:,col]):
                hist=np.asarray(p["counts"][axis])
                if hist.sum() != p["in_plot"][axis]:
                    raise ValueError("Stellar density does not conserve in-range pairs")
                im=ax.pcolormesh(edges,edges,np.ma.masked_equal(hist.T,0),cmap="viridis",norm=norm,
                                 rasterized=True)
                ax.plot(edges[[0,-1]],edges[[0,-1]],lw=.7,ls="--",color="#777777")
                ax.set(xlim=edges[[0,-1]],ylim=edges[[0,-1]],aspect="equal")
                if axis == 0:
                    ax.set_title(f"{label}\n$N={int(p['dark']):,}$")
                else:
                    ax.set_xlabel(f"External PM {UNIT}")
                if col == 0:
                    ax.set_ylabel("This work $" + AXES[axis] + "$ " + UNIT)
        fig.colorbar(im,ax=grid.ravel().tolist(),orientation="horizontal",shrink=.73,
                     pad=.04,label=r"Matched stars per (1 mas yr$^{-1}$)$^2$ bin")
        save(fig,output,"P4_stellar_motion")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--stripe",type=Path)
    p.add_argument("--gps",type=Path)
    a=p.parse_args()
    plot(a.stripe,a.gps,a.output)
