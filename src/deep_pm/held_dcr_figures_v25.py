"""Draw the observed held-galaxy zero points and projected DCR diagnostic."""
import argparse
from pathlib import Path

import healpy as hp
import numpy as np

from .io import digest, save_json
from .paper_figures_v25 import AXES, STYLE, UNIT, bar, read, save, sky

import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, Normalize


def run(held_summary, density_summary, output):
    held = read(held_summary)
    density = read(density_summary)
    if density["upstream_summary_sha256"] != digest(held_summary):
        raise ValueError("Different held-galaxy diagnostic")
    output.mkdir(exist_ok=True, parents=True)
    rendered = []
    with plt.rc_context(STYLE):
        support = [p for p in held["fit_sample"]["spatial"] if p["n"] >= 30]
        ra, dec = hp.pix2ang(16, [p["pixel"] for p in support], lonlat=True)
        fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.6), layout="constrained",
                                 subplot_kw=dict(projection="mollweide"))
        for j, ax in enumerate(axes):
            plot = sky(ax, ra, dec, [p["median"][j] for p in support], Normalize(-5, 5), "jet", size=7, label_lat=-.55)
            bar(fig, plot, ax, f"${AXES[j]}$ {UNIT}", "both")
        name = "P3c_held_galaxy_zero"
        save(fig, output, name)
        rendered.append(name)

        x = np.asarray(density["x_edges"])
        y = np.asarray(density["y_edges"])
        panels = density["panels"]
        peak = max(np.asarray(p["hist"]).max() for p in panels)
        fig, axes = plt.subplots(1, 2, sharex=True, sharey=True, figsize=(7.2, 3.0), layout="constrained")
        for j, (ax, panel) in enumerate(zip(axes, panels)):
            hist = np.ma.masked_less_equal(np.asarray(panel["hist"]), 0)
            m = ax.pcolormesh(x, y, hist.T, cmap="Spectral_r", norm=LogNorm(1, peak), rasterized=True)
            line = np.array([x[0], x[-1]])
            lo, hi = panel["exposure_reweighting_95"]
            ax.fill_between(line, lo*line, hi*line, color="black", alpha=.18)
            ax.plot(line, panel["slope"]*line, color="black", linewidth=1.1)
            ax.axhline(0., linestyle="--", color=".45", linewidth=.7)
            ax.set(xlim=(x[0], x[-1]), ylim=(-3., 3.), xlabel=r"Projected DCR predictor norm (mas$^{-1}$)")
            ax.text(.05, .93, f"Exposure set {j+1}", transform=ax.transAxes, va="top")
            ax.tick_params(top=True, right=True)
        axes[0].set_ylabel("Projected residual (noise units)")
        fig.colorbar(m, ax=axes, label="Measurement terms per bin", shrink=.87)
        name = "P6_dcr_projected_residual"
        save(fig, output, name)
        rendered.append(name)

    save_json(output/"v25_dcr_figure_manifest.json",
              dict(baseline=held["baseline"], input_sha256={p.name:digest(p) for p in (held_summary, density_summary)},
                   implementation_sha256=digest(Path(__file__)),
                   supported_pixels=len(support), galaxies_in_supported_pixels=sum(p["n"] for p in support),
                   support=dict(healpix_nside=16, ordering="RING", minimum_galaxies=30, limits=[-5,5]),
                   bins=dict(x=x.tolist(), y=y.tolist(), display_y_limits=[-3., 3.], density_max=int(peak)),
                   files={f"{name}.{suffix}":digest(output/f"{name}.{suffix}")
                          for name in rendered for suffix in ("pdf", "png")}))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("held_summary", type=Path)
    p.add_argument("density_summary", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    run(a.held_summary, a.density_summary, a.output)
