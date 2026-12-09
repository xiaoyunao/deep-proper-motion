"""Companion panels for stellar recovery and PM differences versus native magnitude."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from .paper_figures_v25 import STYLE, UNIT, read, save


def plot(stripe, gps, output):
    gps_rows = []
    for key,row in read(gps)["bins"].items():
        interval, strat, field = key.split("/")
        if (strat,field) != ("all","all"):
            continue
        lo,hi = map(float,interval.split("-"))
        gps_rows.append(dict(lo=lo,hi=hi,original=dict(rate=row["original_alone"]/row["eligible"]),
                             expanded=row["retained_original_or_long_increment"],
                             before_delta=row["difference_to_gps1"]["original"],
                             new_delta=row["difference_to_gps1"]["long_increment"]))
    samples=[("Stripe 82 HLC",read(stripe)["bins"]),("GPS1+ ordinary fields",gps_rows)]
    colors=["#194b75","#ab472b"]
    with plt.rc_context(STYLE):
        fig,grid=plt.subplots(3,2,figsize=(7.2,6.7),layout="constrained",sharex="col",sharey="row")
        for col,(title,rows) in enumerate(samples):
            a,b,c=grid[:,col]
            a.set_title(title)
            ordered=sorted(rows,key=lambda r:r["lo"])
            edges=[r["lo"] for r in ordered]+[ordered[-1]["hi"]]
            for k,(kind,metric) in enumerate(zip(("original","expanded"),("before_delta","new_delta"))):
                color=colors[k]
                a.stairs([100*r[kind]["rate"] for r in ordered],edges,color=color,
                         label=("M0","M0 + long-baseline")[k],baseline=None)
                for ax,stat in ((b,"median"),(c,"nmad")):
                    for axis,ls in enumerate(("-","--")):
                        values=[r[metric][stat][axis] if r[metric]["n"]>=30 else np.nan for r in ordered]
                        ax.stairs(values,edges,color=color,ls=ls,baseline=None,lw=1.4)
            b.axhline(0,color=".6",lw=.7)
            a.set_ylim(0,103)
            c.set_xlabel("HLC $r$ (mag)" if col==0 else "PS1 $r$ (mag)")
            c.set_xlim(edges[0],edges[-1])
        grid[0,0].set_ylabel("Recovery (%)")
        grid[1,0].set_ylabel("Median $\\Delta\\mu$ "+UNIT)
        grid[2,0].set_ylabel("NMAD $\\Delta\\mu$ "+UNIT)
        grid[0,1].legend(frameon=False,loc="lower left",fontsize=8)
        grid[1,0].plot([],[],color="black",ls="-",label=r"$\mu_{\alpha *}$")
        grid[1,0].plot([],[],color="black",ls="--",label=r"$\mu_{\delta}$")
        grid[1,0].legend(frameon=False,fontsize=8,ncol=2,loc="upper left")
        for color,label in zip(colors,["Original","Recovered"]):
            grid[2,0].plot([],[],color=color,label=label)
        grid[2,0].legend(frameon=False,fontsize=8,loc="upper left")
        save(fig,output,"P4b_stellar_magnitude")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("stripe","gps","output"):
        p.add_argument(arg,type=Path)
    args=p.parse_args()
    plot(args.stripe,args.gps,args.output)
