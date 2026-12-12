"""Render aggregate motion recovery; verify or redraw the science-anchor figures."""
from argparse import ArgumentParser
from pathlib import Path
import re

import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import numpy as np
from . import paper_production_v27 as paper
from .io import digest,read_summary,save_json
from .paper_figures_v25 import STYLE,save


def coverage_time(data,geometry,out,*,joint_cells=False):
    cells=np.asarray(geometry["cells"])
    index=geometry["columns"].index("joint_multi_epoch")
    valid=cells[:,index]>0
    ra,dec=cells[valid,:2].T
    area=np.rad2deg(1.)*(np.sin(np.deg2rad(dec+1))-np.sin(np.deg2rad(dec)))
    if not np.isclose(cells[:,index].sum(), geometry["areas_sqdeg"]["joint_multi_epoch"]):
        raise ValueError("Sky cells do not integrate to the adopted joint opportunity")
    values=np.asarray(data)
    if joint_cells:
        supported=set(zip(ra,dec))
        values=values[[tuple(r[:2]) in supported for r in values]]
    fig,axs=plt.subplots(1,2,figsize=(7.25,2.65),subplot_kw={"projection":"mollweide"},layout="constrained")
    for ax,x,y,v,norm,cmap,title,unit,extend in (
        (axs[0],ra,dec,100*cells[valid,index]/area,Normalize(0,100),"viridis",
         "Joint multi-epoch opportunity","Cell area with support (%)","neither"),
        (axs[1],values[:,0],values[:,1],values[:,3],Normalize(0,22),"jet_r" if joint_cells else "viridis",
         "Finite fits in joint cells" if joint_cells else "Finite fits at J2015.5","Median time baseline (yr)","max")):
        image=paper.sky(ax,x+.5,y+.5,v,norm,cmap,size=2,label_lat=-.65,paper_labels=True)
        ax.set_title(title,loc="left",fontsize=9)
        paper.bar(fig,image,ax,unit,extend)
    stem="finite_motion_baseline"
    save(fig,out,stem)
    return [stem]


def recovery(data,out):
    variables=(("speed_bin","Reference speed (mas/yr)",[50,100,300,1000,2000]),
               ("G_bin","Gaia DR3 G (mag)",[None,16,18,20]),
               ("span_bin","Ground detection time span (yr)",[0,5,10,15,20,None]),
               ("density_bin","Finite ground solutions / deg²",[0,30000,60000,100000,None]))
    with plt.rc_context(STYLE):
        fig,axes=plt.subplots(2,2,figsize=(7.35,5.35),sharey=True,layout="constrained")
        for ax,(key,title,edges) in zip(axes.flat,variables):
            for stage,color,style in (("old","#ab4627","--"),("adopted","#264a82","-")):
                rows=[r for r in data["results"] if r["stage"]==stage and r["dimension"]==key]
                points=[]
                for r in rows:
                    if not r["recovery"]["n"]: continue
                    lo=float(re.split(r"[, ]+",r["bin"][1:-1])[0])
                    ix=0 if lo<0 else edges.index(lo)
                    offset=.045 if stage=="adopted" else -.045
                    points.append((ix+offset,r["recovery"]["rate"],*r["recovery"]["wilson95"]))
                if points:
                    xy=np.array(sorted(points)).T
                    ax.errorbar(xy[0],xy[1],yerr=np.maximum(0,np.vstack([xy[1]-xy[2],xy[3]-xy[1]])),
                                fmt="o",ls=style,color=color,ms=3.4,lw=1,capsize=2,label=stage.capitalize())
            def edge(v):
                return f"{v//1000}k" if v>=10000 else str(v)
            labels=[("<"+edge(hi) if lo is None else "≥"+edge(lo) if hi is None else edge(lo)+"–"+edge(hi))
                    for lo,hi in zip(edges,edges[1:])]
            ax.set_xticks(range(len(labels)),labels,rotation=18,ha="right")
            ax.set_xlabel(title)
            ax.set_ylim(-.03,1.03)
            ax.tick_params(top=True,right=True)
        axes[0,0].legend(frameon=False,fontsize=8)
        for ax in axes[:,0]: ax.set_ylabel("Held-source recovery")
        save(fig,out,"held_ground_motion_recovery")


def run(repo):
    summaries=repo/"results/summary"
    base=repo/"figures"
    out=base/"v28_production"
    readback=summaries/"v28_master_readback.json"
    new=read_summary(readback)
    stems=[]
    reused={}
    plt.rcParams.update(STYLE)
    if new.get("all_scientific_rows_identical"):
        old=summaries/"v27_production_science_complete_summary.json"
        registry=read_summary(summaries/"v27_production_figures_complete_summary.json")
        if digest(old)!=new["original_science"] or registry["input"]!=digest(old):
            raise ValueError("Unchanged catalogue and figure inputs do not agree")
        for name,sha in registry["figures"].items():
            path=base/"v27_production/complete"/name
            if digest(path)!=sha: raise ValueError("Changed parent science figure")
            reused[str(path.relative_to(repo))]=sha
    else:
        q=new["qso"]
        stems+=coverage_time(new["time_map"],read_summary(summaries/"v27_production_area_complete_summary.json"),out)
        stems+=paper.maps(new["held_galaxy"],out,"held_galaxy_zero_scatter")
        for key,name in (("[21.0, 22.0)","21_22"),("[22.0, 22.5)","22_22p5"),
                         ("[22.5, 23.0)","22p5_23"),("[23.0, 23.5)","23_23p5")):
            stems+=paper.maps([r for r in q["spatial"] if r["mag"]==key],out,"qso_zero_scatter_"+name)
        stems+=paper.density_panels(q,out,"qso_magnitude_pm")
        stems+=paper.paired_improvement(q["strict_three"],out)
        for dataset,values in new["stellar_density"].items():
            stems+=paper.density_panels(values,out,dataset.lower().replace("+","_plus")+"_pm",dataset)
        stems+=paper.stellar_recovery(new,out)
        stems+=paper.variance_panels(new["variance"],out)
    held=summaries/"v28_held_motion.json"
    recovery(read_summary(held),out)
    stems+=["held_ground_motion_recovery","ground_motion_trajectories","held_galaxy_magnitude_residual"]
    files={str(p.relative_to(repo)):digest(p) for stem in stems for p in [out/(stem+".pdf"),out/(stem+".png")]}
    save_json(out/"figure_sources.json",dict(geometry=digest(summaries/"v27_production_area_complete_summary.json"),master_readback=digest(readback),held=digest(held),
        archive=digest(summaries/"v28_archive_and_seasons.json"),products=files,identical_parent_figures=reused))


if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("repo",type=Path)
    run(p.parse_args().repo)
