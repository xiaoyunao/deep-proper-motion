"""Paper density of held-out residuals along the local zenith."""
from argparse import ArgumentParser
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.patheffects as effects
from matplotlib.colors import LogNorm
import numpy as np
from .paper_figures_v25 import STYLE, read, save


def plot(summary,output):
    result=read(summary)
    usable=[c for c in result["groups"] if c["status"]=="fit"]
    component=max(usable,key=lambda c:c["trained_references"])
    records=component["direction_density"]
    x=np.asarray(component["x_edges"])
    y=np.asarray(component["y_edges"])
    picks=[kind for kind in ("APO/r","DECam/g","Mosaic3/z")
           if all(records.get(kind+"/"+m,{}).get("in_plot",0)>0 for m in ("null","physical"))]
    if not picks:
        raise ValueError("No held-out geometry for the selected survey bands")
    maximum=max(np.max(records[k+"/"+m]["histogram"]) for k in picks for m in ("null","physical"))
    with plt.rc_context(STYLE):
        fig,axes=plt.subplots(len(picks),2,squeeze=False,figsize=(6.4,2.8*len(picks)),
                              sharex=True,sharey=True,layout="constrained")
        norm=LogNorm(1,max(2,maximum))
        for row,k in enumerate(picks):
            for col,(model,title) in enumerate([("null","Group offsets"),("physical","Group offsets + residual DCR")]):
                ax=axes[row,col]
                record=records[k+"/"+model]
                h=np.asarray(record["histogram"])
                if h.sum()!=record["in_plot"]:
                    raise ValueError("Held count mismatch")
                im=ax.pcolormesh(x,y,np.ma.masked_equal(h.T,0),norm=norm,cmap="viridis",rasterized=True)
                ax.axhline(0,lw=.65,color="#777777",ls="--")
                trend=np.array([value if count>=20 else np.nan for count,value in record["bin_medians"]])
                line,=ax.plot((x[:-1]+x[1:])/2,trend,color="#c74428",lw=1.35)
                line.set_path_effects([effects.withStroke(linewidth=2.7,foreground="white"),effects.Normal()])
                ax.set_title(f"{k} · {title}",fontsize=9)
                ax.text(.97,.95,f"$N={record['count']:,}$",ha="right",va="top",transform=ax.transAxes)
                if col==0:
                    ax.set_ylabel("Zenith residual (mas)")
                if row==len(picks)-1:
                    ax.set_xlabel(r"$(C-C_0)\,\tan z$ (mag)")
        fig.colorbar(im,ax=axes.ravel().tolist(),orientation="horizontal",shrink=.72,label="Held-out visits per bin")
        output.mkdir(exist_ok=True,parents=True)
        save(fig,output,"P3_colour_geometry")


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("summary",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    plot(a.summary,a.output)
