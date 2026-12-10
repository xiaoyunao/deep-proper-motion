"""Fit a common residual colour response on a registered cross-footprint sample."""
from pathlib import Path
import os

import numpy as np
import pandas as pd

from .astrometry import project
from .color_design_v26 import fit, fold, observing_geometry
from .coordinate_metric import forward_jacobian, native_covariance
from .held_sky_v26 import calibration
from .io import digest, save_json
from .reference_visits_v26 import read


def registration(entries):
    stripe=[e for e in entries if abs(np.mean(e["spec"]["dec"]))<1.1 and abs((np.mean(e["spec"]["ra"])+180)%360-180)<50]
    picks={e["core"]:e for group,k in [(entries,896),(stripe,96)] for e in (group[i] for i in np.linspace(0,len(group)-1,min(k,len(group)),dtype=int))}
    return list(picks.values())


def colors(frame):
    early=frame.survey.eq("SDSS")
    src=frame.loc[early,["reference","psf_ri","color"]].copy()
    for c,low,high in [("psf_ri",-1,2.5),("color",-1,4)]:
        src[c]=src[c].where(src[c].between(low,high))
    av=src.groupby("reference")[["psf_ri","color"]].median()
    return np.where(early,frame.reference.map(av.psf_ri),frame.reference.map(av.color))


def design(frame,center):
    kind,v,am,groups=observing_geometry(frame,center)
    f=frame.copy()
    f["kind"]=kind
    f["fold"]=pd.Series(groups).map({g:fold(g) for g in set(groups)}).to_numpy()
    f["condition"]=groups
    f["refcolor"]=colors(f)
    f["airmass_geometry"]=am
    return f,v


def core_model(base,comp,frame,archive=None,*,output=None,strict=False,eligible_kinds=None, independent_filter=None):
    root=base/"v2.4/joint"
    path=root/f"reference/component-{comp:04d}/private_c0_unfiltered.npz"
    center,names,offset,_,gcov,sha=calibration(path)
    ids=names.get_indexer(frame["group"])
    ok=ids>=0
    frame=frame.loc[ok].reset_index(drop=True)
    ids=ids[ok]
    j=forward_jacobian(frame.ra_deg,frame.dec_deg,center)
    inv=np.linalg.inv(j)
    common=inv@gcov[ids]@inv.transpose(0,2,1)
    ok=(np.diagonal(common,axis1=1,axis2=2)<=144).all(axis=1)
    f,v=design(frame.loc[ok].reset_index(drop=True),center)
    if output is not None:
        from .unified_selection_v27 import observing_night
        from .paired_reference_v27 import test_fold
        nights=observing_night(f)
        f["condition"]=nights
        f["fold"]=nights.map(test_fold)
    j=j[ok]
    xy=project(f.ra_deg,f.dec_deg,center)-offset[ids[ok]]
    c=j@native_covariance(f[["sigma_e","sigma_n"]].to_numpy())@j.transpose(0,2,1)
    # Keep complete held-out observing groups outside the nuisance fit as well.
    train=f.fold.ne(0)&~f.is_holdout
    if output is not None:
        train &= ~f.external_origin & f.condition.notna()
        if strict=="native":
            train &= f.native_good
        elif strict:
            train &= f.reference_eligible
    usable=f.kind.notna()&np.isfinite(v).all(axis=1)&np.isfinite(f.refcolor)
    stats=f.loc[train&usable].groupby("kind").agg(refs=("reference","nunique"),groups=("condition","nunique"))
    kinds=stats.index[(stats.refs>=80)&(stats.groups>=4)].tolist()
    if eligible_kinds is not None:
        kinds=[name for name in kinds if name in eligible_kinds]
    if not kinds:
        return dict(component=int(comp),status="insufficient_joint_colour_geometry")
    centers={}; domain={}
    for name in kinds:
        a=f.loc[train&usable&f.kind.eq(name),"refcolor"]
        centers[name]=float(a.median())
        domain[name]=np.quantile(a,[.01,.99]).tolist()
    supported=usable&f.kind.isin(kinds)
    for name in kinds:
        lo,hi=domain[name]
        supported &= ~f.kind.eq(name)|f.refcolor.between(lo,hi)
    feat=np.zeros_like(v)
    feat[supported]=v[supported]*(f.loc[supported,"refcolor"]-f.loc[supported,"kind"].map(centers)).to_numpy()[:,None]
    enough=f.loc[train].groupby("reference")["group"].nunique()
    rows=train&f.reference.isin(enough.index[enough>=2])
    training=f.loc[rows].reset_index(drop=True)
    bootstrap={}
    draw_info={}
    if archive is None:
        groups,m0,m1,beta=fit(training,xy[rows],c[rows],feat[rows],kinds)
    else:
        from .colour_reference_draws_v26 import input_draws
        directions=np.where(supported.to_numpy()[:,None],v,0.)
        draw_input=input_draws(training,path,archive,directions[rows],stored_deltas=output is not None)
        groups,m0,m1,beta,samples,draw_info=fit(training,xy[rows],c[rows],feat[rows],kinds,draw_input)
        bootstrap=dict(zip(["null_draw_delta","color_draw_delta","beta_draw_delta"],samples))
    folder=base/"v2.6/private_colour" if output is None else output
    co=folder/f"component-{comp}.npz"
    np.savez_compressed(co,groups=groups.to_numpy(str),null=m0,color=m1,beta=beta,kinds=np.array(kinds,dtype=str),
                        pivot=[centers[k] for k in kinds],domain=[domain[k] for k in kinds],graph=sha,**bootstrap)
    index=groups.get_indexer(f["group"])
    null=np.zeros_like(xy)
    alternative=np.zeros_like(xy)
    null[index>=0]=m0[index[index>=0]]
    alternative[index>=0]=m1[index[index>=0]]
    scale=f.kind.map(dict(zip(kinds,beta))).fillna(0).to_numpy()
    alternative+=feat*scale[:,None]
    # Predict positions for complete held groups of unseen galaxies using only
    # other groups of that galaxy for its reference position.
    ref=f.loc[f.is_holdout & f.fold.ne(0)].index.to_numpy()
    evaluation=f.is_holdout & f.fold.eq(0) & supported
    if output is not None:
        evaluation &= f.external_origin
    if independent_filter is not None:
        evaluation &= independent_filter(f)
    test=f.index[evaluation].to_numpy()
    diagnostics=[]
    density={}
    x_edges=np.linspace(-2.5,2.5,51)
    y_edges=np.linspace(-240.,240.,81)
    for tag,offsets in [("null",null),("physical",alternative)]:
        covinv=np.linalg.inv(c[ref])
        ww=pd.DataFrame(covinv.reshape(-1,4)).groupby(f.reference.to_numpy()[ref]).sum()
        prec=np.einsum("nij,nj->ni",covinv,xy[ref]-offsets[ref])
        rr=pd.DataFrame(prec).groupby(f.reference.to_numpy()[ref]).sum().reindex(ww.index)
        loc=np.linalg.solve(ww.to_numpy().reshape(-1,2,2),rr.to_numpy()[:,:,None])[:,:,0]
        match=ww.index.get_indexer(f.reference.to_numpy()[test])
        selected=test[match>=0]
        res=xy[selected]-offsets[selected]-loc[match[match>=0]]
        coords=np.linalg.solve(j[selected],res[:,:,None])[:,:,0]
        for k in kinds:
            positions=f.kind.to_numpy()[selected]==k
            ix=selected[positions]
            if not len(ix):
                continue
            z=np.linalg.solve(j[ix],feat[ix,:,None])[:,:,0]
            rel=coords[positions]
            zenith=np.linalg.solve(j[ix],v[ix,:,None])[:,:,0]
            length=np.linalg.norm(zenith,axis=1)
            away=length>1e-8
            signed_x=(f.refcolor.to_numpy()[ix][away]-centers[k])*length[away]
            toward=np.einsum("ni,ni->n",rel[away],zenith[away])/length[away]
            hist=np.histogram2d(signed_x,toward,bins=[x_edges,y_edges])[0].astype(int)
            # Calculate trends on the full ordinate range; display limits only clip the histogram.
            trend=[]
            for left,right in zip(x_edges[:-1],x_edges[1:]):
                values=toward[(signed_x>=left)&(signed_x<right)]
                trend.append([len(values),float(np.median(values)) if len(values)>=20 else None])
            density[k+"/"+tag]=dict(count=int(away.sum()),in_plot=int(hist.sum()),
                                     histogram=hist.tolist(),bin_medians=trend)
            for condition,ind in f.iloc[ix].groupby("condition").indices.items():
                diagnostics.append(dict(model=tag,kind=k,condition=condition,n=len(ind),
                    cross=float((rel[ind]*z[ind]).sum()),info=float((z[ind]**2).sum()),
                    east=float(np.median(rel[ind,0])),north=float(np.median(rel[ind,1]))))
    pd.DataFrame(diagnostics).to_parquet(folder/f"leave-group-{comp}.parquet",index=False)
    result={}
    for k,b in zip(kinds,beta):
        cc={}
        for m in ["null","physical"]:
            records=[r for r in diagnostics if r["kind"]==k and r["model"]==m]
            info=sum(r["info"] for r in records)
            cc[m]=dict(held_visits=sum(r["n"] for r in records),independent_groups=len(records),
                       directional_slope=sum(r["cross"] for r in records)/info if info else None)
        result[k]=dict(beta=float(b),domain=domain[k],pivot=centers[k],**cc)
    return dict(component=int(comp),status="fit",solution=digest(co),trained_references=f.loc[rows,"reference"].nunique(),
        trained_observations=int(rows.sum()),graph=sha,conditions=result,
        bootstrap=draw_info,direction_density=density,x_edges=x_edges.tolist(),y_edges=y_edges.tolist())


def run(base,archive=None):
    work=base/"v2.6"
    root=base/"v2.4/joint"
    plan=root/"registration/private_full_coordinate_plan.json"
    if read(work/"reference-intake/receipt.json")["ticket"]["plan"]!=digest(plan):
        raise ValueError("Wrong footprint for colour experiment")
    selected=registration(read(plan)["cores"])
    folder=work/"private_colour"
    folder.mkdir(exist_ok=True)
    save_json(folder/"selection.json",dict(cores=[e["core"] for e in selected],registry_sha256=digest(plan)))
    parts=[]
    for e in selected:
        path=work/"visits"/(e["core"]+".parquet")
        ticket=read(path.with_suffix(".json"))
        if not ticket["rows"]:
            continue
        if digest(path)!=ticket["sha256"]:
            raise ValueError("Changed colour metadata")
        # The intake includes all held objects. Thin by physical identity in the
        # same deterministic way everywhere to keep the diagnostic in memory.
        f=pd.read_parquet(path)
        chosen=(~f.is_holdout)|(pd.util.hash_pandas_object(f.reference,index=False).to_numpy()%64==0)
        parts.append(f.loc[chosen,["reference","group","component","is_holdout","ra_deg","dec_deg","sigma_e","sigma_n",
            "band","survey","instrument","exposure_id","detection_id","observation_time","color","psf_ri"]])
    frame=pd.concat(parts,ignore_index=True)
    if frame.detection_id.duplicated().any():
        raise ValueError("Repeated calibration measurements")
    results=[]
    for comp,g in frame[frame.component>=0].groupby("component"):
        results.append(core_model(base,int(comp),g.reset_index(drop=True),archive))
    save_json(work/"public/v26_colour_geometry_summary.json",dict(cores=len(selected),groups=results,
        purpose="Held-out static-galaxy positions with complete observing-group holdout. The PM decision needs separate validation objects and coefficient covariance."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sdss-sas",type=Path)
    args=p.parse_args()
    if args.sdss_sas is not None and not (args.sdss_sas/"photoObj").is_dir():
        raise ValueError("Missing SDSS photometric uncertainty inputs")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",args.sdss_sas)
