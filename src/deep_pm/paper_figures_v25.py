"""Publication layout for real frozen catalogue statistics."""
import argparse
import gzip
import json
from pathlib import Path

from astropy.coordinates import SkyCoord
import astropy.units as u
import healpy as hp
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, TwoSlopeNorm
from matplotlib.ticker import FixedLocator, NullLocator
import numpy as np

from .io import digest, save_json

STYLE = {"font.family": "serif", "font.serif": ["Times New Roman", "STIXGeneral", "DejaVu Serif"],
         "mathtext.fontset": "stix", "font.size": 9, "axes.labelsize": 10,
         "xtick.direction": "in", "ytick.direction": "in", "axes.linewidth": .8, "pdf.fonttype": 42}
METHODS = (("ours","This work","#214b79"),("xiao","Xiao et al. (2025)","#a54131"),("nsc","NSC DR2","#167b61"))
AXES = (r"\mu_{\alpha *}",r"\mu_\delta")
UNIT = r"(mas yr$^{-1}$)"


def read(path):
    open_file = gzip.open if path.suffix==".gz" else open
    with open_file(path,"rt") as f:
        return json.load(f)


def sky_lon(ra):
    return -np.deg2rad((np.asarray(ra)-270.+180.)%360.-180.)


def sky(ax, ra, dec, values, norm, cmap, size=.8, label_lat=None, *, paper_labels=False):
    lon = sky_lon(ra)
    dec=np.asarray(dec)
    finite = np.isfinite(values)
    points=ax.scatter(lon[finite],np.deg2rad(dec[finite]),c=np.asarray(values)[finite],s=size,
                      cmap=cmap,norm=norm,edgecolors="none",rasterized=True,zorder=3)
    ticks=np.arange(-150,151,30)
    ax.set_xticks(np.deg2rad(ticks))
    ax.set_xticklabels([str((270-t)%360) for t in ticks],fontsize=7)
    ax.set_yticks(np.deg2rad(np.arange(-75,76,15)))
    ax.tick_params(axis="y", labelsize=7)
    ax.tick_params(axis="x", pad=1)
    if paper_labels:
        from matplotlib import patheffects
        ax.xaxis.set_zorder(4.5)
        for tick in ax.get_xticklabels():
            tick.set_zorder(6)
            tick.set_path_effects([patheffects.withStroke(linewidth=2.2, foreground="white")])
    ax.grid(True,ls="--",lw=.35,color=".70",zorder=0)
    gal=SkyCoord(l=np.linspace(0,360,721)*u.deg,b=np.zeros(721)*u.deg,frame="galactic").icrs
    g_lon, g_lat = sky_lon(gal.ra.deg),gal.dec.rad
    for idx in np.split(np.arange(len(g_lon)),np.nonzero(abs(np.diff(g_lon))>np.pi)[0]+1):
        ax.plot(g_lon[idx],g_lat[idx],color="#8347a0",lw=.7,zorder=4)
    # Anchor the caption to a smooth, visible segment of the projected b=0 line.
    label_lon=-.63 if paper_labels else -.12
    i=np.argmin(np.hypot(g_lon-label_lon,g_lat-(-.30 if label_lat is None else label_lat)))
    xy=ax.transData.transform(np.column_stack((g_lon[i:i+2],g_lat[i:i+2])))
    dx,dy=xy[1]-xy[0]
    angle=(np.degrees(np.arctan2(dy,dx))+90)%180-90
    anchor = {} if label_lat is None else {"va": "center", "rotation_mode": "anchor"}
    ax.annotate("Galactic Plane",(g_lon[i],g_lat[i]),xytext=(1,4),textcoords="offset points",
                color="#8347a0",fontsize=6.5,rotation=angle,ha="center",zorder=5,**anchor)
    return points


def bar(fig, plot, ax, label, extend="neither"):
    fig.colorbar(plot,ax=ax,orientation="horizontal",shrink=.83,pad=.13,aspect=30,extend=extend,label=label)


def save(fig, output, stem):
    for suffix in ("pdf","png"):
        fig.savefig(output/f"{stem}.{suffix}",dpi=300,bbox_inches="tight")
    plt.close(fig)


def sky_support(summary, output):
    a,d,n,t,area=np.asarray(summary["sky"]["cells"]).T
    density=np.divide(n,area,out=np.full_like(n,np.nan),where=area>0)
    fig, ax=plt.subplots(2,1,figsize=(7.2,7.4),subplot_kw={"projection":"mollweide"},layout="constrained")
    first=sky(ax[0],a+.5,d+.5,density,LogNorm(10,100000),"viridis")
    bar(fig,first,ax[0],r"Source density (deg$^{-2}$)","both")
    from matplotlib.colors import Normalize
    second=sky(ax[1],a+.5,d+.5,t,Normalize(5,22),"jet_r")
    bar(fig,second,ax[1],"Median joint baseline (yr)","both")
    save(fig,output,"P1_density_baseline")


def qso_maps(data, output):
    for stem, kinds in (("P3a_qso_zero",("east","north")),("P3b_qso_gain",("xiao","nsc"))):
        fig, ax=plt.subplots(2,2,figsize=(7.2,4.45),subplot_kw={"projection":"mollweide"},layout="constrained")
        for row, kind in enumerate(kinds):
            gain = kind in ("xiao","nsc")
            limit = (50. if kind=="xiao" else 90.) if gain else 5.
            for col, lo in enumerate((21,22)):
                cells=[c for c in data["faint"][str(lo)]["map"] if c["common"]>=data["map_definition"]["display_min"]]
                ra,dec=hp.pix2ang(data["map_definition"]["healpix_nside"], [c["pixel"] for c in cells],lonlat=True)
                values=np.array([c["improvement_percent"][kind] if gain
                                 else c["catalogues"]["ours"]["median"][int(kind=="north")] for c in cells])
                plot=sky(ax[row,col],ra,dec,values,TwoSlopeNorm(0,-limit,limit),"RdBu" if gain else "jet",.9)
                if row==0:ax[row,col].set_title(f"${lo}\\leq r<{lo+1}$",pad=7)
            label = (f"P68 improvement over {'Xiao' if kind=='xiao' else 'NSC DR2'} (%)" if gain
                     else rf"Median ${AXES[row]}$ {UNIT}")
            bar(fig,plot,list(ax[row]),label,"both")
        save(fig,output,stem)


def mesh(ax, dist, x, y, norm):
    count = np.array(dist["count"]).T
    return ax.pcolormesh(x,y,np.ma.masked_equal(count,0),cmap="Spectral_r",norm=norm,rasterized=True)


def trend(ax, dist, edges, step=1):
    n, median, spread = np.asarray(dist["trend"],dtype=float).T
    keep=np.isfinite(median) & (np.arange(len(n))%step==0)
    centers=(np.asarray(edges[1:])+edges[:-1])*.5
    ax.errorbar(centers[keep],median[keep],yerr=spread[keep],
                fmt="^",color="#c51625",ecolor="black",ms=2.7,lw=.65,zorder=3)
    return centers, median, spread


def qso_density(summary, output):
    x,y=summary["bins"]["qso_r"],summary["bins"]["qso_pm"]
    data=summary["qso"]["axes"]
    norm=LogNorm(1,max(np.max(v["count"]) for v in data.values()))
    fig,axs=plt.subplots(3,2,figsize=(7.2,4.4),sharex="col",sharey="row",
                         gridspec_kw={"height_ratios":[3.8,1,1]},layout="constrained")
    for i,axis in enumerate("en"):
        line=axs[:,i];plot=mesh(line[0],data[axis],x,y,norm)
        c,m,s=trend(line[0],data[axis],x)
        line[0].set_title(rf"${AXES[i]}$ {UNIT}",loc="left")
        line[0].set_ylim(-30,30)
        line[1].plot(c,m,"^-",color="#c51625",ms=2,lw=.8)
        line[1].axhline(0,ls="--",lw=.6,color=".3")
        line[2].plot(c,s,"k-",lw=.9)
        line[1].set_ylabel("Median")
        line[2].set_ylabel("NMAD")
        line[2].set_xlabel("Spectroscopic r (mag)")
    fig.colorbar(plot,ax=list(axs[0]),location="top",fraction=.04,aspect=30,label="QSOs per bin")
    save(fig,output,"P2a_qso_density")


def s82_motion(summary, output):
    edges=summary["bins"]["s82_pm"]
    data=summary["s82"]["axes"]
    norm=LogNorm(1,max(np.max(v[k]["count"]) for v in data.values() for k in ("motion","residual")))
    fig,axs=plt.subplots(2,2,figsize=(7.2,5.55),sharex="col",sharey="row",
                         gridspec_kw={"height_ratios":[3.8,1.45]},layout="constrained")
    for i,axis in enumerate("en"):
        top,bottom=axs[:,i]
        plot=mesh(top,data[axis]["motion"],edges,edges,norm)
        mesh(bottom,data[axis]["residual"],edges,edges,norm)
        top.plot(edges,edges,"k--",lw=.7)
        bottom.axhline(0,ls="--",lw=.7,color="black")
        trend(top,data[axis]["motion"],edges,4)
        trend(bottom,data[axis]["residual"],edges,4)
        top.set_ylim(edges[0],edges[-1])
        top.set_xlim(edges[0],edges[-1])
        top.set_ylabel(rf"HLC ${AXES[i]}$ {UNIT}")
        bottom.set_ylabel(rf"$\Delta {AXES[i]}$ {UNIT}")
        bottom.set_xlabel(rf"This work ${AXES[i]}$ {UNIT}")
        bottom.set_ylim(-30,30)
    fig.colorbar(plot,ax=list(axs[0]),location="top",fraction=.04,aspect=30,label="Stars per bin")
    save(fig,output,"P4a_s82_motion")


def comparisons(data, output, stellar=False):
    if stellar:
        subset=data["magnitude"]
    else:
        subset=data["fine_magnitude"]
    centers=np.array([np.mean([float(x) for x in label.split("-")]) for label in subset])
    fig,ax=plt.subplots(1,2,figsize=(7.2,2.9),sharex=True,layout="constrained")
    for key,label,color in METHODS:
        if stellar:
            val=[d["delta_to_hlc"][key] if d["common"]>=20 else {} for d in subset.values()]
            y1=[v.get("radial_p68",np.nan) for v in val]
            y2=[100*d["matched"][key]["rate"] if d["parent"]>=20 else np.nan for d in subset.values()]
        else:
            val=[d.get("catalogues",{}).get(key,{}) if d["common"]>=20 else {} for d in subset.values()]
            y1=[v.get("p68",np.nan) for v in val]
            y2=[100*v["tail_gt20"]["rate"] if "tail_gt20" in v else np.nan for v in val]
        ax[0].plot(centers,y1,"o-",color=color,ms=3,label=label)
        ax[1].plot(centers,y2,"o-",color=color,ms=3)
    ax[0].legend(frameon=False,fontsize=8)
    ax[0].set_ylabel(("HLC difference " if stellar else "")+"Radial P68 "+UNIT)
    ax[1].set_ylabel("HLC recovery (%)" if stellar else r"$|\boldsymbol{\mu}|>20$ mas yr$^{-1}$ (%)")
    for a in ax:a.set_xlabel("HLC clipped PSF r (mag)" if stellar else "Spectroscopic r (mag)")
    save(fig,output,"P4b_s82_depth" if stellar else "P2b_qso_precision")


def run(statistics, qso, s82, output):
    data=read(statistics); quality=read(qso); stellar=read(s82)
    for value in (quality,stellar):
        if value["closure_sha256"]!=data["closure_sha256"]:
            raise ValueError("Inconsistent science closure across figure inputs")
    output.mkdir(parents=True,exist_ok=True)
    with plt.rc_context(STYLE):
        sky_support(data,output)
        qso_density(data,output)
        qso_maps(quality,output)
        s82_motion(data,output)
        comparisons(quality,output)
        comparisons(stellar,output,stellar=True)
    save_json(output/"v25_paper_manifest.json",dict(baseline=data["baseline"],closure_sha256=data["closure_sha256"],
        inputs_sha256={f.name:digest(f) for f in (statistics,qso,s82)}, implementation_sha256=digest(Path(__file__)),
        files_sha256={f.name:digest(f) for f in sorted(output.glob("P*")) if f.suffix in (".png",".pdf")},
        maps=dict(projection="Mollweide",central_ra_deg=270,zero_limits_masyr=[-5,5],baseline_limits_yr=[5,22],
                  improvement_limits_pct=dict(xiao=[-50,50],nsc=[-90,90]),qso_map=quality["map_definition"]),
        samples=dict(qso=data["qso"]["parent"],s82=data["s82"]["parent"],catalogue=data["sky"]["catalogue"]),
        bin_definitions=data["bins"], trend=data["trend_definition"], dpi=300))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for x in ("statistics","qso","s82","output"):p.add_argument(x,type=Path)
    a=p.parse_args();run(a.statistics,a.qso,a.s82,a.output)
