"""Paper-size directional residual distributions from the frozen independent nights."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
from matplotlib.ticker import StrMethodFormatter
import numpy as np

from .io import digest, save_json
from .paper_figures_v25 import STYLE


def points(file, instrument):
    measured = json.loads(file.read_text())
    component = next(g for g in measured["groups"] if g["component"] == 0)
    null = component["direction_density"][instrument+"/null"]
    physical = component["direction_density"][instrument+"/physical"]
    if null["count"] != physical["count"] or not null["count"]:
        raise ValueError("Missing paired geometric residuals")
    return component, null, physical


def run(repo):
    results = repo/"results/summary"
    quality = results/"v27_quality_geometry_summary.json"
    all_bands = results/"v27_original_allband_mechanism_summary.json"
    panels = [(name, points(file, name)) for name, file in (
        ("DECam/g", quality), ("DECam/r", quality),
        ("DECam/VR", quality), ("APO/r", all_bands))]
    density_max = max(np.max(panel[1]["histogram"]) for _, panel in panels)
    plt.rcParams.update(STYLE)
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.0), layout="constrained", sharex=True, sharey=True)
    methods = [("Base", "#2166ac", "o"), ("Physical DCR", "#b2182b", "^")]
    manifest = {}
    for ax, (instrument, (component, null, physical)) in zip(axes.flat, panels):
        xe = np.asarray(component["x_edges"])
        ye = np.asarray(component["y_edges"])
        h = np.asarray(null["histogram"])
        heat = ax.pcolormesh(xe, ye, np.ma.masked_less(h.T, 1), cmap="Greys",
                             norm=LogNorm(vmin=1, vmax=density_max), rasterized=True)
        ax.axhline(0, color=".45", linestyle=":", linewidth=.7)
        centres = (xe[1:]+xe[:-1])/2
        counts = h.sum(axis=1)
        cumulative = np.cumsum(counts)/counts.sum()
        domain = centres[np.searchsorted(cumulative, [.025,.975])]
        domain = np.clip(domain,-1.8,1.8)
        for (label, color, marker), measure, tag in zip(methods, [null, physical], ["null", "physical"]):
            bins = np.array([np.nan if y is None else y for _, y in measure["bin_medians"]])
            ax.plot(centres, bins, color=color, marker=marker, markersize=2.3, linewidth=1)
            slope = component["conditions"][instrument][tag]["directional_slope"]
            ax.plot(domain,domain*slope,ls="--",lw=.85,color=color,alpha=.8)
        ax.set(xlim=(-1.8, 1.8), ylim=(-150, 150))
        ax.set_title(f"{instrument}   $N={null['count']:,}$", loc="left", fontsize=10)
        manifest[instrument] = dict(count=null["count"], slope=component["conditions"][instrument], base_density_visible=int(
            h[np.ix_((xe[:-1]<1.8)&(xe[1:]>-1.8),(ye[:-1]<150)&(ye[1:]>-150))].sum()))
    for ax in axes[:,0]:
        ax.set_ylabel("Zenith residual (mas)")
    for ax in axes[1]:
        ax.set_xlabel(r"$(C-C_0)\tan z$ (mag)")
    axes[1,1].legend(handles=[Line2D([], [], label=label, color=color, marker=mark, lw=1, markersize=3)
                               for label,color,mark in methods], loc="upper right", fontsize=7, frameon=False)
    fig.colorbar(heat, ax=axes, orientation="horizontal", shrink=.69, pad=.05, aspect=32,
                 label="Base measurements per bin",ticks=[2**k for k in range(12) if 2**k<=density_max],
                 format=StrMethodFormatter("{x:.0f}"))
    out = repo/"figures/v27"
    out.mkdir(parents=True,exist_ok=True)
    paths = [out/("held_zenith_residuals."+suffix) for suffix in ("pdf","png")]
    for path in paths:
        fig.savefig(path,dpi=320)
    plt.close(fig)
    save_json(results/"v27_held_zenith_figure_summary.json",
              dict(input={p.name:digest(p) for p in (quality,all_bands)},
                   output={p.name:digest(p) for p in paths},panels=manifest,
                   scope="DECam native-quality fit and APO original-reference mechanism check; grey density is baseline. "
                         "Line segments show directional no-intercept slopes over the central 95% of the displayed baseline histogram, points are bin medians with >=20 measurements. "
                         "Figure is a conditional held-night position comparison; candidate proper motions assessed separately."))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    run(p.parse_args().repo)
