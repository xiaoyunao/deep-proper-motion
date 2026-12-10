"""Render figures tied to one completed production science and geometry manifest."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, Normalize, TwoSlopeNorm
import numpy as np

from .io import digest,save_json
from .paper_figures_v25 import STYLE,bar,save,sky
from .reference_visits_v26 import read


def maps(data,output,stem):
    g=[r for r in data if r["n"]>=30 and r["groups"]>=5]
    if not g:
        return []
    fig,axs=plt.subplots(2,2,figsize=(7.2,5.1),layout="constrained",subplot_kw={"projection":"mollweide"})
    for i,k in enumerate(["median","nmad"]):
        norm=TwoSlopeNorm(vmin=-4,vcenter=0,vmax=4) if k=="median" else Normalize(0,12)
        cmap="RdBu_r" if k=="median" else "viridis"
        for j,axis in enumerate(["East","North"]):
            ax=axs[i,j]
            artist=sky(ax,[r["ra"] for r in g],[r["dec"] for r in g],[r[k][j] for r in g],norm,cmap,size=2.4,paper_labels=True)
            ax.set_title(axis,loc="left",fontsize=10)
            bar(fig,artist,ax,("Median" if i==0 else "NMAD")+r" (mas yr$^{-1}$)","both" if i==0 else "max")
    save(fig,output,stem)
    return [stem]


def paired_improvement(data,output):
    rows=data.get("spatial",[])
    if not rows:
        return []
    fig,axs=plt.subplots(2,2,figsize=(7.2,5.1),layout="constrained",subplot_kw={"projection":"mollweide"})
    for j,(baseline,label,extent) in enumerate([("xiao","Xiao et al. (2025)",50),("nsc","NSC DR2",80)]):
        norm=TwoSlopeNorm(vmin=-extent,vcenter=0,vmax=extent)
        for i,(mag,title) in enumerate([("[21.0, 22.0)","21 ≤ r < 22"),("[22.0, 23.0)","22 ≤ r < 23")]):
            values=[r for r in rows if r["mag"]==mag and r["improvement_pct"][baseline] is not None]
            ax=axs[i,j]
            artist=sky(ax,[r["ra"] for r in values],[r["dec"] for r in values],
                       [r["improvement_pct"][baseline] for r in values],norm,"RdBu",size=3,paper_labels=True)
            ax.set_title(f"{label}   {title}",loc="left",fontsize=9)
        bar(fig,artist,axs[:,j],r"$100\,[1-P_{68}/P_{68,\,\mathrm{ref}}]$ (%)","both")
    stem="qso_same_object_improvement"
    save(fig,output,stem)
    return [stem]


def time_baseline(data,output):
    if not data:
        return []
    _,ax=plt.subplots(figsize=(7.2,3.4),layout="constrained",subplot_kw={"projection":"mollweide"})
    values=np.asarray(data)
    a,d,_,t=values.T
    artist=sky(ax,a+.5,d+.5,t,Normalize(5,22),"jet_r",size=3,paper_labels=True)
    bar(ax.figure,artist,ax,"Median time baseline (yr)","both")
    stem="finite_motion_baseline"
    save(ax.figure,output,stem)
    return [stem]


def heat(ax,values,norm,trend=True):
    counts=np.asarray(values["density"])
    px,py=values["x_edges"],values["y_edges"]
    image=ax.pcolormesh(px,py,np.ma.masked_less(counts.T,1),cmap="Spectral_r",norm=norm,rasterized=True)
    if trend and len(values["trend"]):
        rows=np.asarray(values["trend"])
        ax.errorbar(rows[:,0],rows[:,1],yerr=rows[:,2],fmt="^",color="#b2182b",
                    ecolor=".18",markersize=3,elinewidth=.55,capsize=1)
    return image


def density_panels(data,output,stem,signature="QSO"):
    if not data:
        return []
    if signature=="QSO":
        fig,axs=plt.subplots(1,2,figsize=(7.2,3.8),layout="constrained",sharey=True)
        values=[data[k+"_density"] for k in ("e","n")]
        norm=LogNorm(1,max(2,max(np.max(v["density"]) for v in values)))
        for component,ax,v in zip(("East","North"),axs,values):
            c=heat(ax,v,norm)
            ax.axhline(0,color=".30",ls="--",linewidth=.6)
            ax.set_xlabel("Observed source r (mag)")
            ax.set_title(component,loc="left")
        axs[0].set_ylabel(r"Proper motion (mas yr$^{-1}$)")
    else:
        fig,axs=plt.subplots(2,2,figsize=(7.2,5.2),layout="constrained",sharex="col",gridspec_kw={"height_ratios":[2.6,1.5]})
        norm=LogNorm(1,max(2,max(np.max(p["density"]) for q in data.values() for p in q.values())))
        for j,k in enumerate("en"):
            for i,tag in enumerate(["paired","residual"]):
                v=data[k][tag]
                ax=axs[i,j]
                c=heat(ax,v,norm)
                if i==0:
                    ax.plot([-45,45],[-45,45],ls="--",color=".4",linewidth=.65)
                    ax.set_title("East" if j==0 else "North",loc="left")
                else:
                    ax.axhline(0,color=".4",ls="--",linewidth=.65)
                    ax.set_xlabel(r"Adopted proper motion (mas yr$^{-1}$)")
        axs[0,0].set_ylabel(signature+r" (mas yr$^{-1}$)")
        axs[1,0].set_ylabel(r"Difference (mas yr$^{-1}$)")
    fig.colorbar(c,ax=axs,orientation="horizontal",shrink=.70,aspect=35,pad=.03,label="Sources per bin")
    save(fig,output,stem)
    return [stem]


def run(repo,scope):
    src=repo/"results/summary"/f"v27_production_science_{scope}_summary.json"
    data=read(src)
    out=repo/"figures/v27_production"/scope
    out.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update(STYLE)
    result=time_baseline(data.get("time_map"),out)
    result.extend(maps(data["held_galaxy"],out,"held_galaxy_zero_scatter"))
    q=data["qso"]
    for magnitude,label in [("[21.0, 22.0)","21_22"),("[22.0, 22.5)","22_22p5"),("[22.5, 23.0)","22p5_23")]:
        result.extend(maps([g for g in q["spatial"] if g["mag"]==magnitude],out,"qso_zero_scatter_"+label))
    if q.get("e_density"):
        result.extend(density_panels(q,out,"qso_magnitude_pm"))
    result.extend(paired_improvement(q.get("strict_three",{}),out))
    for dataset,g in data["stellar_density"].items():
        result.extend(density_panels(g,out,dataset.lower().replace("+","1")+"_pm",dataset))
    save_json(repo/"results/summary"/f"v27_production_figures_{scope}_summary.json",dict(input=digest(src),scope=scope,
            figures={f.name:digest(f) for s in result for f in [out/(s+".pdf"),out/(s+".png")]},
            caption_scope="Fixed master input, source observed r, independent reference roles, physical influence-group uncertainty. "
                          "Stationary maps show actual NSIDE16 centres with >=30 sources and >=5 groups. Scatter is 1.4826 MAD. "
                          "Comparison maps use NSIDE32 centres and at least 30 shared spectra. Positive fractional improvements are blue. "
                          "External differences may share SDSS measurement noise."))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("scope",choices=["complete","ready"])
    a=p.parse_args()
    run(a.repo,a.scope)
