"""Proper-motion variance versus true joint time span for a sky-stratified sample."""
import argparse
from pathlib import Path

from matplotlib.colors import LogNorm
import matplotlib.pyplot as plt
import numpy as np

from .paper_figures_v25 import STYLE, read, save


def plot(source, out):
    data = read(source)
    x = np.array(data["time"])
    y = np.array(data["fraction"])
    groups = data["groups"]
    maximum = max(np.max(s["counts"]) for s in groups.values())
    with plt.rc_context(STYLE):
        fig, axes = plt.subplots(2, 2, sharex=True, sharey=True, figsize=(7.2, 5.1),
                                 layout="constrained")
        for row, mag in enumerate([21, 22]):
            for col, runs in enumerate(["single", "multiple"]):
                s = groups.get(f"{mag}/{runs}")
                ax = axes[row,col]
                if s is None:
                    ax.set_title("No sampled sources")
                    continue
                hist = np.array(s["counts"])
                im = ax.pcolormesh(x, y, np.ma.masked_equal(hist.T,0), cmap="viridis",
                                   norm=LogNorm(1,maximum), rasterized=True)
                ax.plot((x[1:]+x[:-1])/2, np.array(s["weighted_median"], dtype=float),
                        c="#c43626", lw=1.3)
                ax.set_title(f"{mag} ≤ r < {mag+1}, {runs} SDSS run" + ("s" if col else "") + f"\nN = {s['n']:,}")
                if row == 1:
                    ax.set_xlabel("Joint time span (yr)")
                if col == 0:
                    ax.set_ylabel("SDSS fraction of PM variance")
        fig.colorbar(im,ax=axes.ravel().tolist(),orientation="horizontal",pad=.02,shrink=.6,
                     label="Sampled sources per bin")
        out.mkdir(parents=True, exist_ok=True)
        save(fig,out,"P5_precision_conditions")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("output",type=Path)
    a = p.parse_args()
    plot(a.source,a.output)
