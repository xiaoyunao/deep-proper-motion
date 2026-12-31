"""Reproduce panels 05a, 05c with figures, source data and the numerical ledger.

Private inputs are unnecessary. PYTHONPATH=src python -B "$(git ls-files '*v228_repeatplot.py')"
05b is the separate v2.28 matched comparison. These panels use the published
v2.27 audit and the original first-T evaluation without reopening identities.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from matplotlib.colors import LogNorm
from matplotlib.ticker import MultipleLocator, FormatStrFormatter
from deep_pm.paper_figures_v25 import STYLE, plt

RELEASE = "2ff18ee3bab1cd3da56ba26ff2d546a1869c5ac5bed87e5dc3c867b1ca1ecffa"
FROZEN = {
    "audit":"e2bcdd634c5e74c58238366fbb1d89cc6eaddf4cca3d95b898d51ee28aef49ee",
    "score":"ccbfbd7ab62d29955adf68afd26edad6d702da3ed2e58bbe922bc946b12858bf",
    "groups":"c380a8eed816f6d6d404aa1569dbb208ea4fb54f29bcb20a831092b55c4250f9",
}
BINS = [21.,21.5,22.,22.5]
LINES = [
    ("many/both","Both ends split","#234e79","o","-"),
    ("many/late","NSC split, multiple scans","#b13d34","s","-"),
    ("one/late","NSC split, one scan","#d28710","D","-"),
    ("many/SDSS","Held SDSS scan","#234e79","^","--"),
    ("many/NSC","Held NSC night, multiple scans","#b13d34","v","--"),
    ("one/NSC","Held NSC night, one scan","#d28710","P","--"),
]


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def load(summary):
    data = {}
    for name,s in FROZEN.items():
        p = summary/("v227_"+name+".json")
        if digest(p)!=s:
            raise ValueError("changed signed audit summary: "+name)
        data[name] = json.loads(p.read_text())
    if any(x.get("signature",x.get("release"))!=RELEASE for x in data.values()):
        raise ValueError("incompatible release")
    return data


def save(fig,out,stem):
    for ext,opt in [("pdf",dict(metadata={"CreationDate":None,"ModDate":None})),("png",{})]:
        fig.savefig(out/(stem+"."+ext),bbox_inches="tight",dpi=300,**opt)
    plt.close(fig)


def table(dst,z):
    with dst.open("w",newline="",encoding="utf-8") as f:
        writer = csv.DictWriter(f,list(z[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(z)


def coverage(d,out):
    strata = {(c,x,m):(n,k) for c,x,m,n,k in d["counts"]}
    assert len(strata)==16 and sum(v[1] for v in strata.values())==6144
    rows = []
    for label,v in sorted(d["split"].items()):
        c,r,m,experiment = label.split("/")
        q = v["source"]
        parent,sampled = strata[c,float(r),m=="many"]
        assert 10<=q["sources"]<=sampled and q["n"]==q["repeat"]["n"]
        row = dict(population=c,r0=r,scans=m,test=experiment,parent=parent,sampled=sampled,
                   used=q["sources"],residuals=q["n"],n_eff_rows=q["n_eff"],
                   units="mas" if experiment in ["SDSS","NSC"] else "mas/yr",
                   P68=q["p68"],P95=q["p95"],median_E=q["median"][0],median_N=q["median"][1])
        for field in ["W0","repeat"]:
            for i,prob in enumerate(["68","95"]):
                row[field+"_joint"+prob] = q[field]["ellipse"][i]
            row[field+"_over5"] = q[field]["five"]
        rows.append(row)
    fn = out/"05a_repeat.csv"
    table(fn,rows)
    fig,ax = plt.subplots(3,2,figsize=(7.2,6.1),sharex=True,sharey="row",
                          gridspec_kw={"height_ratios":[1.,.85,.7]})
    fig.subplots_adjust(left=.105,right=.985,bottom=.095,top=.867,hspace=.08,wspace=.125)
    x = np.asarray(BINS)+.25
    for j,(label,title) in enumerate([("star","Stellar candidates"),("qso","Point-like QSOs")]):
        for item,(tag,desc,col,marker,ls) in enumerate(LINES):
            y = [d["split"][label+"/"+str(b)+"/"+tag]["source"]["repeat"] for b in BINS]
            vals = np.asarray([s["ellipse"]+[s["five"]] for s in y])*100
            for i in range(3):
                ax[i,j].plot(x,vals[:,i],color=col,marker=marker,linestyle=ls,
                    linewidth=1.1,markersize=4.1 if item<3 else 4.7,
                    markerfacecolor=col if item<3 else "white",markeredgewidth=.9,label=desc)
        ax[0,j].set_title(title,fontsize=10,pad=5)
        ax[2,j].set_xlabel(r"Observed $r$ (mag)")
        for i,(target,ylim,ticks,ylabel) in enumerate([
                (68.,(43.,94.),[50,60,70,80,90],"68% coverage (%)"),
                (95.,(72.,102.),[75,80,85,90,95,100],"95% coverage (%)"),
                (None,(-.13,2.6),[0.,.5,1.,1.5,2.,2.5],r"$P(D>5)$ (%)")]):
            a = ax[i,j]
            if target:
                a.axhline(target,color=".23",linestyle=(0,(3,2)),lw=.8,zorder=0)
            if j==0:
                a.set_ylabel(ylabel)
            a.set(xlim=(21.,23.),ylim=ylim,yticks=ticks)
            a.xaxis.set_major_locator(MultipleLocator(.5))
            a.xaxis.set_minor_locator(MultipleLocator(.25))
            a.xaxis.set_major_formatter(FormatStrFormatter("%.1f"))
            a.tick_params(top=True,right=True,which="both",labelsize=8.25)
            a.text(.965,.08 if i<2 else .84,"("+chr(97+2*i+j)+")",transform=a.transAxes,ha="right",fontsize=9)
    handles,names = ax[0,0].get_legend_handles_labels()
    order = [0,3,1,4,2,5]
    fig.legend([handles[i] for i in order],[names[i] for i in order],loc="upper center",
               ncol=3,frameon=False,handlelength=2.2,columnspacing=1.6,fontsize=8.15)
    save(fig,out,"05a_repeat")
    return dict(sha256=digest(fn),series=[q[0] for q in LINES],bins=BINS,bin_width=.5,
        n_sampled=sum(v[1] for v in strata.values()),rows=len(rows),mode="per source then across subjects",
        n_independent_blocks=None,reason="public split summaries have no per-person block labels",
        split_observable="difference of fitted motions, mas/yr",held_observable="position residual, mas",
        tail="Mahalanobis radius >5",probabilities=[.68,.95])


def matched(d):
    a,b = [np.asarray(d["maps"][k]["values"]) for k in ("21","22")]
    ids,i,j = np.intersect1d(a[:,0],b[:,0],return_indices=True)
    x,y = a[i,3:5],b[j,3:5]
    assert (a[i,6]==b[j,6]).all() and min(a[i,5].min(),b[j,5].min())>=10
    rows = [dict(cell32=int(t),block8=int(l[6]),n21=int(l[5]),n22=int(r[5]),
              east21=l[3],north21=l[4],east22=r[3],north22=r[4]) for t,l,r in zip(ids,a[i],b[j])]
    labels,inv,n = np.unique(a[i,6],return_inverse=True,return_counts=True)
    info = d["common"]
    assert len(ids)==info["cells"] and len(n)==info["blocks"]
    assert info["members"]==[int(a[i,5].sum()),int(b[j,5].sum())]
    eff = float(n.sum()**2/(n@n))
    np.testing.assert_allclose(eff,info["effective"])
    z = np.column_stack([x,y,x*y,x*x,y*y,np.ones(len(x))])
    sums = np.zeros((len(labels),z.shape[1]))
    np.add.at(sums,inv,z)

    def cov(m):
        m = np.atleast_2d(m)
        z = m[:,:-1]/m[:,-1,None]
        tx,ty,uv,xx,yy = np.split(z,5,axis=1)
        cross = uv-tx*ty
        trace = cross.sum(1)
        rho = trace/np.sqrt(((xx-tx*tx).sum(1)*(yy-ty*ty).sum(1)))
        return np.column_stack([cross,trace,rho,ty-tx])

    central = cov(sums.sum(0))[0]
    np.testing.assert_allclose(central[3:],np.r_[info["T"]["rho"],info["T"]["dark_minus_bright"]],atol=2e-8)
    # Equal cells; re-sample the same 215 large patches for both bins and axes.
    blocks = len(labels)
    rng = np.random.default_rng(228)
    nboot=10000
    bag = rng.multinomial(blocks,np.full(blocks,1./blocks),size=nboot)
    # Accumulate identical paired draws in block order, independent of BLAS threading.
    total = np.zeros((len(bag), sums.shape[1]), dtype=np.float64)
    for index, row in enumerate(sums):
        total += bag[:, index, None] * row
    boot = cov(total)
    ci = np.quantile(boot,[.025,.975],axis=0)
    # Simultaneous Bonferroni bounds over both covariance axes only.
    simultaneous = np.quantile(boot[:,:2],[.0125,.9875],axis=0)
    delete = cov(sums.sum(axis=0)-sums)
    return rows,x,y,dict(cells=len(rows),members=info["members"],n_blocks=blocks,n_eff_blocks=eff,
                 peak=float(n.max()/n.sum()),seed=228,draws=nboot,columns=["cross_E","cross_N","trace","rho","dE","dN"],
                 values=central.tolist(),ci95=ci.tolist(),joint_axes95=simultaneous.tolist(),
                 delete_one=[delete.min(0).tolist(),delete.max(0).tolist()],
                 explanation="cross products of centred T cell medians, equal cells. No additive floor assumed.")


def density(d,out):
    rows,x,y,record=matched(d)
    fn = out/"05c_same_sky.csv"
    table(fn,rows)
    record.update(sha256=digest(fn),bin_width=.5,minimum_n_per_magnitude=10,
                  norm="log count",display_limits=[-6,6],median_min_cells=30,
                  median_bin_edges=list(range(-4,5)),summary=[])
    fig,axs=plt.subplots(1,2,figsize=(7.2,3.95),sharex=True,sharey=True)
    fig.subplots_adjust(left=.105,right=.97,bottom=.205,top=.84,wspace=.125)
    edges=np.arange(-6.,6.01,.5)
    curves=[]
    for j in range(2):
        counts,_,_=np.histogram2d(x[:,j],y[:,j],bins=[edges,edges])
        curves.append(counts)
    maximum=max(q.max() for q in curves)
    record["colour_lim"]=[1,int(maximum)]
    for j,label in enumerate([r"\mu_{\alpha *}",r"\mu_\delta"]):
        a=axs[j]
        counts=curves[j]
        a.axhline(0.,c=".5",ls=":",lw=.6)
        a.axvline(0.,c=".5",ls=":",lw=.6)
        lay=a.pcolormesh(edges,edges,np.ma.masked_equal(counts.T,0),cmap="Spectral_r",
                        norm=LogNorm(vmin=1.,vmax=maximum),rasterized=True,zorder=1)
        a.plot([-6,6],[-6,6],"k--",lw=.8)
        tracks=[]
        for lo in range(-4,4):
            valid=(x[:,j]>=lo)&(x[:,j]<lo+1)
            if valid.sum()<30:
                continue
            h=y[valid,j]
            m=np.median(h)
            err=np.median(abs(h-m))*1.4826
            a.errorbar(lo+.5,m,yerr=err,fmt="^",mfc="#bf1724",mec="white",mew=.45,ms=6.3,
                       ecolor="k",elinewidth=.95,capsize=0,zorder=4)
            tracks.append([lo,int(valid.sum()),float(m),float(err)])
        record["summary"].append(dict(omitted=len(x)-int(counts.sum()),tracks=tracks))
        a.set(xlim=(-6.,6.),ylim=(-6.,6.),xticks=np.arange(-6,7,2),yticks=np.arange(-6,7,2))
        a.set_aspect("equal")
        a.tick_params(top=True,right=True,which="both")
        a.set_xlabel(r"$21\leq r<22$   "+r"$\widetilde{"+label+r"}$ (mas yr$^{-1}$)")
        a.text(.04,.92,"("+chr(97+j)+")",transform=a.transAxes)
    axs[0].set_ylabel(r"$22\leq r<23$   cell median (mas yr$^{-1}$)")
    cb=fig.colorbar(lay,cax=fig.add_axes([.222,.91,.631,.029]),orientation="horizontal")
    cb.set_label("Common sky cells per bin",fontsize=9)
    cb.ax.xaxis.set_label_position("top")
    ticks=[v for v in [1,2,5,10,20,50,100] if v<=maximum]
    cb.set_ticks(ticks,labels=[str(v) for v in ticks])
    cb.ax.minorticks_off()
    save(fig,out,"05c_same_sky")
    return record


def draw(summary,out):
    d=load(summary)
    out.mkdir(exist_ok=True,parents=True)
    manifest=dict(release=RELEASE,input_sha256=FROZEN,mode="published v2.27 historical audit, T / W0 / repeat",
        split=coverage(d["audit"],out),paired_sky=density(d["score"],out),
        field_curve=d["score"]["fields"],apertures={})
    for k in ("ordinary","cross"):
        block=d["groups"]["production"][k]
        q=block["mean"]
        np.testing.assert_allclose(np.asarray(q["independent"])+np.asarray(q["shared"]),q["full"])
        np.testing.assert_allclose(np.diag(q["full"]),np.square(q["se"]))
        manifest["apertures"][k]=dict(n=q["n"],radius_deg=block["radius_deg"],se=q["se"],
                                     shared_sd=np.sqrt(np.diag(q["shared"])).tolist(),
                                     naive=q["naive_se"],contrast_se=block["contrast"]["se"])
    (out/"05_repeat_evidence.json").write_text(json.dumps(manifest,indent=2,allow_nan=False)+"\n")
    print(json.dumps({k:r for k,r in manifest["paired_sky"].items() if k not in ["summary"]}))
    print(manifest["apertures"])


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--summary",type=Path,default=Path("results/summary"))
    p.add_argument("--out",type=Path,default=Path("figures/v228"))
    args=p.parse_args()
    with plt.rc_context(STYLE):
        draw(args.summary,args.out)
