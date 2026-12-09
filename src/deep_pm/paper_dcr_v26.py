"""Paper density of held-out residuals along the local zenith."""
from argparse import ArgumentParser
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np
from .paper_figures_v25 import STYLE, read, save


def plot(summary,output):
    result=read(summary)
    by_kind={}
    for component in result["groups"]:
        if component["status"] != "fit":
            continue
        for name,record in component["direction_density"].items():
            kind,model=name.rsplit("/",1)
            counts=np.asarray(record["histogram"])
            if int(counts.sum()) != record["in_plot"]:
                raise ValueError("Density count disagrees")
            x=np.asarray(component["x_edges"])
            y=np.asarray(component["y_edges"])
            if kind not in by_kind:
                by_kind[kind]=dict(x=x,y=y,null=np.zeros_like(counts),physical=np.zeros_like(counts))
            stored=by_kind[kind]
            if not (np.array_equal(x,stored["x"]) and np.array_equal(y,stored["y"])):
                raise ValueError("Different physical bins")
            stored[model]+=counts
    # Use the most populated independent NSC band and SDSS r if supported.
    # Other bands retain their full count distributions in the public summary.
    ranks=sorted(by_kind,key=lambda k:-by_kind[k]["null"].sum())
    picks=([k for k in ranks if k=="APO/r"]+[k for k in ranks if k!="APO/r"][:1])
    picks=[k for k in picks if by_kind[k]["null"].sum() and by_kind[k]["physical"].sum()]
    if not picks:
        raise ValueError("No held-out support")
    with plt.rc_context(STYLE):
        fig,axes=plt.subplots(len(picks),2,squeeze=False,figsize=(6.4,2.8*len(picks)),
                              sharex=True,sharey=True,layout="constrained")
        norm=LogNorm(1,max(2,max(by_kind[k][m].max() for k in picks for m in ["null","physical"])))
        for row,k in enumerate(picks):
            for col,(model,title) in enumerate([("null","Group offsets"),("physical","Group offsets + residual DCR")]):
                ax=axes[row,col]
                h=by_kind[k][model];x=by_kind[k]["x"];y=by_kind[k]["y"]
                im=ax.pcolormesh(x,y,np.ma.masked_equal(h.T,0),norm=norm,cmap="viridis",rasterized=True)
                ax.axhline(0,lw=.65,color="#777777",ls="--")
                ax.set_title(f"{k} · {title}",fontsize=9)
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
