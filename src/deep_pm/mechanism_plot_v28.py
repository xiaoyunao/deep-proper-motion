"""Paper figure from the released, binned held-galaxy residual distributions."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np
from .io import digest,read_summary,save_json
from .paper_figures_v25 import STYLE,save


def run(source,out):
    f=read_summary(source)
    xe,ye=map(np.array,(f["magnitude_edges"],f["residual_edges"]))
    rows=f["rows"]
    vmax=max(np.max(r["hist"]) for r in rows)
    out.mkdir(exist_ok=True,parents=True)
    with plt.rc_context(STYLE):
        fig,axes=plt.subplots(2,2,figsize=(7.2,5.6),sharex=True,sharey=True,layout="constrained")
        for ax,r in zip(axes.flat,rows):
            n=np.array(r["hist"]).T
            if n.sum()!=r["plotted"]:
                raise ValueError("Histogram denominator differs")
            pc=ax.pcolormesh(xe,ye,np.ma.masked_equal(n,0),norm=LogNorm(1,max(2,vmax)),cmap="Spectral_r",rasterized=True)
            mid=(xe[:-1]+xe[1:])/2
            band=np.array([s["quantiles"] or [np.nan]*3 for s in r["trend"]])
            ax.axhline(0,color=".38",lw=.6,ls="--")
            ax.plot(mid,band[:,1],color="black",lw=1.5)
            ax.plot(mid,band[:,0],color="black",lw=.7,ls=":")
            ax.plot(mid,band[:,2],color="black",lw=.7,ls=":")
            ax.text(.035,.955,r["kind"].replace("/"," "),transform=ax.transAxes,va="top",
                    bbox=dict(facecolor="white",edgecolor="none",alpha=.85,pad=1.5))
            ax.tick_params(top=True,right=True)
        fig.supxlabel("Observed single-visit band magnitude",fontsize=10)
        fig.supylabel("Group-centred residual toward zenith (mas)",fontsize=10)
        fig.colorbar(pc,ax=axes.ravel().tolist(),label="Held galaxy visits per bin",aspect=35,shrink=.82,pad=.02)
        save(fig,out,"held_galaxy_magnitude_residual")
    save_json(out/"mechanism_manifest.json",dict(source_sha=digest(source),minimum_quantile_count=30,
        bin_widths=dict(observed_magnitude_mag=float(xe[1]-xe[0]),zenith_residual_mas=float(ye[1]-ye[0])),panels=[{k:r[k] for k in ("kind","visits","plotted","references","groups")} for r in rows],
        products={k:digest(out/k) for k in ("held_galaxy_magnitude_residual.pdf","held_galaxy_magnitude_residual.png")}))


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("aggregate",type=Path)
    ap.add_argument("output",type=Path)
    a=ap.parse_args()
    run(a.aggregate,a.output)

