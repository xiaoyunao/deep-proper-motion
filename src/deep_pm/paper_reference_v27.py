"""Render the reference-class and held-night DCR distributions from signed aggregates."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from .paper_figures_v25 import STYLE
from .io import digest,save_json


def run(repo):
    data=repo/"results/summary"
    directory=repo/"figures/v27"
    directory.mkdir(exist_ok=True,parents=True)
    spectra=data/"v27_reference_spectral_classes_summary.json"
    groups=data/"v27_original_allband_mechanism_summary.json"
    classes=json.loads(spectra.read_text())
    trial=json.loads(groups.read_text())
    plt.rcParams.update(STYLE)
    fig,axes=plt.subplots(2,3,figsize=(7.2,4.6),layout="constrained")
    x=np.array(classes["x_edges"])
    y=np.array(classes["y_edges"])
    for ax,cls in zip(axes[0],["STAR","GALAXY","QSO"]):
        counts=np.array(classes["density"].get("True/"+cls,np.zeros((len(x)-1,len(y)-1))))
        if counts.sum():
            mesh=ax.pcolormesh(x,y,np.ma.masked_less(counts.T,1),norm=LogNorm(vmin=1,vmax=max(2,counts.max())),cmap="viridis",rasterized=True)
            fig.colorbar(mesh,ax=ax,orientation="horizontal",shrink=.72,aspect=25,label="Objects per bin")
        xx=np.linspace(0,1.2)
        for delta in [-.1,0,.1]:
            ax.plot(xx,1.7*xx-.17+delta,color="#b54432",lw=.8,ls="--" if delta else "-")
        ax.set(xlim=(0,1.2),ylim=(-.5,3),xlabel=r"$(g-r)_0$ (mag)",title=f"{cls}   $N={int(counts.sum()):,}$")
    axes[0,0].set_ylabel(r"$(g-z)_0$ (mag)")
    selected=next(g for g in trial["groups"] if g["component"]==0)
    xe=np.array(selected["x_edges"])
    ye=np.array(selected["y_edges"])
    for ax,kind in zip(axes[1],["APO/r","DECam/g","DECam/VR"]):
        if kind+"/null" not in selected["direction_density"]:
            ax.text(.5,.5,"Insufficient support",transform=ax.transAxes,ha="center")
            ax.set_title(kind)
            continue
        both=selected["direction_density"]
        a=both[kind+"/null"]
        h=np.asarray(a["histogram"])
        if h.sum():
            ax.pcolormesh(xe,ye,np.ma.masked_less(h.T,1),cmap="Greys",norm=LogNorm(vmin=1,vmax=max(2,h.max())),rasterized=True)
        for k,color,label in [("null","#2166ac","Base"),("physical","#b2182b","DCR")]:
            med=np.array([np.nan if y is None else y for _,y in both[kind+"/"+k]["bin_medians"]])
            ax.plot((xe[1:]+xe[:-1])/2,med,color=color,lw=1.2,label=label)
        ax.axhline(0,color=".4",ls=":",lw=.65)
        ax.set(xlim=(-1.8,1.8),ylim=(-150,150),xlabel=r"$(C-C_0)\tan z$ (mag)",title=f"{kind}   $N={a['count']:,}$")
    axes[1,0].set_ylabel("Zenith residual (mas)")
    axes[1,0].legend(loc="upper left",frameon=False,fontsize=7)
    for ax in axes.flat:
        ax.tick_params(labelsize=7)
    output={}
    for suffix in ["pdf","png"]:
        path=directory/("reference_colour_geometry."+suffix)
        fig.savefig(path,dpi=320)
        output[path.name]=digest(path)
    plt.close(fig)
    save_json(data/"v27_reference_figure_manifest_summary.json",dict(inputs={p.name:digest(p) for p in [spectra,groups]},outputs=output,
        scope="Held-out SDSS model-photometry spectral counterparts; lower panels use independent local-night visits. Counts are per displayed histogram or full available visits as labelled."))


if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("repo",type=Path)
    run(p.parse_args().repo)
