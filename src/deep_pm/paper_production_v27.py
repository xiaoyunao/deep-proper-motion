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


def maps(data,output,stem,*,xiao_style=False):
    g=[r for r in data if r["n"]>=30 and r["groups"]>=5]
    if not g:
        return []
    fig,axs=plt.subplots(2,2,figsize=(7.2,5.1),layout="constrained",subplot_kw={"projection":"mollweide"})
    for i,k in enumerate(["median","nmad"]):
        norm=TwoSlopeNorm(vmin=-4,vcenter=0,vmax=4) if k=="median" else Normalize(0,12)
        cmap="RdBu_r" if k=="median" else "viridis"
        if xiao_style and k=="median":
            cmap,norm="jet",Normalize(-5,5)
        for j,axis in enumerate(["East","North"]):
            ax=axs[i,j]
            artist=sky(ax,[r["ra"] for r in g],[r["dec"] for r in g],[r[k][j] for r in g],norm,cmap,
                       size=2.4,label_lat=-.65,paper_labels=True)
            ax.set_title(axis,loc="left",fontsize=10)
            bar(fig,artist,ax,("Median" if i==0 else "NMAD")+r" (mas yr$^{-1}$)","both" if i==0 else "max")
    save(fig,output,stem)
    return [stem]


def paired_improvement(data,output):
    rows=data.get("spatial",[])
    if not rows:
        return []
    bins=[("[21.0, 22.0)","21 ≤ r < 22"),("[22.0, 23.0)","22 ≤ r < 23"),
          ("[23.0, 23.5)","23 ≤ r < 23.5")]
    fig,axs=plt.subplots(len(bins),2,figsize=(7.2,6.8),layout="constrained",subplot_kw={"projection":"mollweide"})
    for j,(baseline,label,extent) in enumerate([("xiao","Xiao et al. (2025)",50),("nsc","NSC DR2",80)]):
        norm=TwoSlopeNorm(vmin=-extent,vcenter=0,vmax=extent)
        for i,(mag,title) in enumerate(bins):
            values=[r for r in rows if r["mag"]==mag and r["improvement_pct"][baseline] is not None]
            ax=axs[i,j]
            artist=sky(ax,[r["ra"] for r in values],[r["dec"] for r in values],
                       [r["improvement_pct"][baseline] for r in values],norm,"RdBu",size=3,
                       label_lat=-.65,paper_labels=True)
            ax.set_title(f"{label}   {title}",loc="left",fontsize=9)
        fig.colorbar(artist,ax=axs[:,j],orientation="horizontal",shrink=.83,pad=.055,aspect=30,
                     extend="both",label=r"$100\,[1-P_{68}/P_{68,\,\mathrm{ref}}]$ (%)")
    stem="qso_same_object_improvement"
    save(fig,output,stem)
    return [stem]


def time_baseline(data,output):
    if not data:
        return []
    _,ax=plt.subplots(figsize=(7.2,3.4),layout="constrained",subplot_kw={"projection":"mollweide"})
    values=np.asarray(data)
    a,d,_,t=values.T
    artist=sky(ax,a+.5,d+.5,t,Normalize(5,22),"jet_r",size=3,label_lat=-.65,paper_labels=True)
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
        fig,axs=plt.subplots(3,2,figsize=(7.2,5),layout="constrained",sharex="col",sharey="row",
                            gridspec_kw={"height_ratios":[3,.9,.9]})
        values=[data[k+"_density"] for k in ("e","n")]
        norm=LogNorm(1,max(2,max(np.max(v["density"]) for v in values)))
        for j,(component,v) in enumerate(zip(("East","North"),values)):
            ax=axs[0,j]
            c=heat(ax,v,norm)
            ax.axhline(0,color=".30",ls="--",linewidth=.6)
            ax.set_title(component,loc="left")
            trend=np.asarray(v["trend"])
            if len(trend):
                axs[1,j].plot(trend[:,0],trend[:,1],"^",color="#b2182b",ms=2.3)
                axs[2,j].plot(trend[:,0],trend[:,2],"^",color="#335a7b",ms=2.3)
            axs[1,j].axhline(0,color=".4",ls="--",linewidth=.55)
            axs[2,j].set_xlabel("Observed source r (mag)")
        axs[0,0].set_ylabel(r"Proper motion (mas yr$^{-1}$)")
        axs[1,0].set_ylabel("Median")
        axs[2,0].set_ylabel("NMAD")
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


def stellar_recovery(data,output):
    cohorts={label:[row for row in data[key] if row["opportunities"]>=30]
             for label,key in (("HLC","hlc"),("GPS1+","gps"))}
    cohorts={label:rows for label,rows in cohorts.items() if len(rows)>=3}
    if not cohorts:
        return []
    fig,axs=plt.subplots(3,1,figsize=(4.3,5.7),layout="constrained",sharex=True)
    for (label,rows),color in zip(cohorts.items(),("#214b79","#a54131")):
        for i,row in enumerate(rows):
            lo,hi=map(float,row["magnitude"][1:-1].split(","))
            mag=(lo+hi)/2
            rate=row["recover"]
            value=rate["rate"]
            lower,upper=rate["wilson95"]
            axs[0].errorbar(mag,value,xerr=(hi-lo)/2,yerr=[[max(0.,value-lower)],[max(0.,upper-value)]],
                            fmt="o",color=color,ms=3.1,capsize=2,linewidth=.7,label=label if i==0 else None)
            measurement=row["all_matched"]
            if measurement["n"]>=30:
                for axis,marker in enumerate(("o","s")):
                    axs[1].plot(mag,measurement["median"][axis],marker,color=color,ms=3.1,
                                mfc=color if axis==0 else "white")
                axs[2].plot(mag,measurement["radial_p68"],"o",color=color,ms=3.1)
    axs[0].legend(frameon=False)
    coverage_lower=min(row["recover"]["wilson95"][0] for rows in cohorts.values() for row in rows)
    axs[0].set_ylim(max(0.,coverage_lower-.02),1.01)
    axs[0].set_ylabel("Recovery fraction")
    axs[1].axhline(0,color=".5",lw=.6,ls="--")
    axs[1].set_ylabel(r"Median $\Delta\mu$ (mas yr$^{-1}$)")
    axs[2].set_ylabel(r"$P_{68}(|\Delta\mu|)$ (mas yr$^{-1}$)")
    axs[2].set_xlabel("External observed r (mag)")
    stem="stellar_recovery_residuals"
    save(fig,output,stem)
    return [stem]


def variance_panels(rows,output,*,include_sdss=False,width=.5):
    modes=[("joint_multi_epoch","Joint multi-epoch"),("joint_two_epoch","Joint two-epoch"),("nsc_only","NSC only")]
    if include_sdss:
        modes.append(("sdss_only","SDSS only"))
    visible=[r for r in rows if r["n"]>=30 and r["lower_r"] is not None and 18<=r["lower_r"]<23.5]
    supported=[(mode,label) for mode,label in modes if any(r["mode"]==mode for r in visible)]
    if not supported:
        return []
    fig,axs=plt.subplots(2,len(supported),figsize=(7.2,4.1),layout="constrained",squeeze=False,sharey=True,sharex=True)
    for j,(mode,title) in enumerate(supported):
        table=sorted((r for r in visible if r["mode"]==mode),key=lambda r:r["lower_r"])
        for i,axis in enumerate(("East","North")):
            ax=axs[i,j]
            for tag,label,color in [("sdss","SDSS","#a54131"),("nsc","NSC","#214b79"),
                                    ("floor","Position floor","#167b61"),("shared_reference","Reference","#8347a0")]:
                ax.plot([r["lower_r"]+min(width,23.5-r["lower_r"])/2 for r in table],[r[f"{tag}_{i+1}"] for r in table],
                        "o-",ms=2.4,linewidth=.75,label=label,color=color)
            if i==0:
                ax.set_title(title,fontsize=9)
            if j==0:
                ax.set_ylabel(f"{axis} variance fraction")
            if i==1:
                ax.set_xlabel("Observed source r (mag)")
    axs[0,0].legend(frameon=False,fontsize=7,loc="upper right")
    stem="motion_variance_by_mode"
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
    for magnitude,label in [("[21.0, 22.0)","21_22"),("[22.0, 22.5)","22_22p5"),
                            ("[22.5, 23.0)","22p5_23"),("[23.0, 23.5)","23_23p5")]:
        result.extend(maps([g for g in q["spatial"] if g["mag"]==magnitude],out,"qso_zero_scatter_"+label))
    if q.get("e_density"):
        result.extend(density_panels(q,out,"qso_magnitude_pm"))
    result.extend(paired_improvement(q.get("strict_three",{}),out))
    for dataset,g in data["stellar_density"].items():
        result.extend(density_panels(g,out,dataset.lower().replace("+","_plus")+"_pm",dataset))
    result.extend(stellar_recovery(data,out))
    result.extend(variance_panels(data["variance"],out))
    save_json(repo/"results/summary"/f"v27_production_figures_{scope}_summary.json",dict(input=digest(src),scope=scope,
            figures={f.name:digest(f) for s in result for f in [out/(s+".pdf"),out/(s+".png")]},
            caption_scope="Fixed master input, source observed r, independent reference roles, physical influence-group uncertainty. "
                          "Stationary maps show actual NSIDE16 centres with >=30 sources and >=5 groups. Scatter is 1.4826 MAD. "
                          "Comparison maps use NSIDE32 centres and at least 30 shared spectra. Positive fractional improvements are blue. "
                          "External recovery uses Wilson 95% bands; stellar bias uses filled east and open north symbols. "
                          "External differences may share SDSS measurement noise. Each variance component is a separate median. "
                          "Those medians do not have to sum to one."))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("scope",choices=["complete","ready"])
    a=p.parse_args()
    run(a.repo,a.scope)
