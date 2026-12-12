"""Close archival ownership and examine annual sampling on deterministic real tracks."""
import os
from pathlib import Path

import duckdb
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric
from astropy.time import Time

from .alias_closure_v25 import literal
from .astrometry import project, years
from .astrometry_weights import parallax_factors
from .coordinate_metric import design_matrix, fit_vector_motion
from .io import digest, read_summary, save_json
from .observed_epochs_v28 import observed_epochs
from .paper_figures_v25 import STYLE, save


def archived(db, folder, out):
    tracks=pd.read_parquet(folder/"private_trajectories.parquet")
    matches=pd.read_parquet(folder/"private_matches.parquet")
    hits=matches.loc[matches.adopted,["trajectory","physical_id","overlaps","source_members","status"]]
    db.register("old_hits",hits)
    db.register("wanted",tracks[["trajectory","ids"]].explode("ids").rename(columns={"ids":"id"}))
    final=db.sql("""SELECT h.* FROM old_hits h ANTI JOIN amendments.aliases a ON h.physical_id=a.previous_id
        UNION ALL BY NAME SELECT w.trajectory,m.physical_id,count(*) AS overlaps,
        max(array_length(r.ids)) AS source_members,'finite' AS status
        FROM wanted w JOIN amendments.adopted_members m USING(id) JOIN amendments.rows r USING(physical_id)
        GROUP BY w.trajectory,m.physical_id""").fetchdf()
    final.to_parquet(out/"private_archive_to_final.parquet",index=False)
    groups=dict(tuple(final.groupby("trajectory")))
    labels=[]
    for t in tracks.itertuples():
        group=groups.get(t.trajectory)
        if group is None:
            label="unowned"
        elif len(group)>1:
            label="split_across_adopted"
        else:
            r=group.iloc[0]
            label="exact" if t.n==r.overlaps==r.source_members else "merged" if t.n==r.overlaps else "partial"
            if r.status!="finite":
                label+="_null"
        labels.append(label)
    tracks["final"]=labels
    table=tracks.groupby(["route","outcome","final"]).size().rename("n").reset_index()
    if int(table.n.sum())!=len(tracks):
        raise ValueError("Archived denominator lost")
    return table.to_dict("records"),matches


def seasonal(frame,center):
    f=frame.loc[np.isfinite(frame.ra_cal_deg+frame.dec_cal_deg+frame.independent_ee_mas2+
                            frame.independent_nn_mas2)].copy()
    mjd=f.observation_time.to_numpy()
    tt=years(mjd)
    xy=project(f.ra_cal_deg,f.dec_cal_deg,center)
    cov=np.zeros((len(f),2,2))
    cov[:,0,0]=f.independent_ee_mas2
    cov[:,1,1]=f.independent_nn_mas2
    epoch=2015.5
    model=fit_vector_motion(xy,tt,cov,epoch)
    # Diagnostic native tangent plane centred on the source. The reference
    # shifts are applied in the graph plane by observed_epochs.
    observer=get_body_barycentric("earth",Time(mjd,format="mjd",scale="tt")).xyz.to_value("AU").T
    factor=parallax_factors(observer,center,np.median(xy,axis=0))
    design=design_matrix(tt,epoch)
    response=np.einsum("pni,ni->p",model.influence,factor)
    independent=factor-np.einsum("nip,p->ni",design,response)
    invcov=np.linalg.inv(cov)*model.weight[:,None,None]
    info=float(np.einsum("ni,nij,nj",independent,invcov,independent))
    parallax=None
    if info>1e-12:
        parallax=float(np.einsum("ni,nij,nj",independent,invcov,model.residual)/info)
    shifts=[]
    yr=np.floor(tt)
    for v in np.unique(yr):
        keep=yr!=v
        if np.unique(yr[keep]).size>=2:
            variant=fit_vector_motion(xy[keep],tt[keep],cov[keep],epoch)
            shifts.append(float(np.linalg.norm(variant.coeff[1]-model.coeff[1])))
    stats=dict(visits=len(f),years=len(set(yr)),span_years=float(np.ptp(tt)),
               pm_change_per_mas_parallax=response[[1,3]].tolist(),
               identifiable_parallax_se_mas=float(info**-.5) if info>1e-12 else None,
               diagnostic_parallax_mas=parallax,max_leave_year_shift_masyr=max(shifts) if shifts else None)
    return tt,xy,model,f,stats


def run(b):
    w=b/"v2.8"
    out=w/"adoption/science"
    out.mkdir(exist_ok=True)
    db=duckdb.connect()
    db.execute(f"ATTACH {literal(w/'adoption/amendments.duckdb')} AS amendments (READ_ONLY)")
    lineage,previous=archived(db,w/"motion-lineage",out)
    new=db.sql("""WITH sample AS (SELECT physical_id,ra_deg,dec_deg,fit_ids FROM amendments.rows
               WHERE sqrt(pm_e*pm_e+pm_n*pm_n)>=50 ORDER BY md5(physical_id) LIMIT 2),
               origins AS (SELECT m.physical_id,list(DISTINCT m.origin ORDER BY m.origin) AS origins
               FROM amendments.member_origins m SEMI JOIN sample USING(physical_id) GROUP BY m.physical_id)
               SELECT s.*,o.origins FROM sample s JOIN origins o USING(physical_id) ORDER BY md5(s.physical_id)""").fetchdf()
    examples=[(r,"amended") for r in new.itertuples()]
    old=previous.loc[previous.adopted & previous.speed.ge(50) & previous.motion_significance.ge(5)].drop_duplicates("physical_id").copy()
    aliases={r[0] for r in db.sql("SELECT previous_id FROM amendments.aliases").fetchall()}
    old=old.loc[~old.physical_id.isin(aliases)].sort_values("physical_id",kind="stable")
    # Fixed speed intervals, then lexical order of member hashes, independent of residual.
    for lo,hi in ((50,100),(100,300),(300,np.inf)):
        candidates=old.loc[old.speed.ge(lo)&old.speed.lt(hi)]
        if candidates.empty: continue
        r=candidates.iloc[0]
        path=b/"v2.7/main-production/origins"/(r.origin+".parquet")
        f=pd.read_parquet(path,filters=[("physical_id","=",r.physical_id)],columns=["physical_id","ra_deg","dec_deg","fit_ids"])
        if len(f)!=1: raise ValueError("Non-unique archived example")
        f["origins"]=[[r.origin]]
        examples.append((next(f.itertuples()),"retained"))
    if not examples: raise ValueError("No real tracks available for examples")
    stats=[]
    plt.rcParams.update(STYLE)
    fig,axs=plt.subplots(len(examples),2,squeeze=False,figsize=(7.2,1.75*len(examples)),layout="constrained")
    for i,(r,label) in enumerate(examples):
        frame=observed_epochs(b,r.fit_ids,r.origins)
        t,xy,model,f,measure=seasonal(frame,(r.ra_deg,r.dec_deg))
        stats.append(dict(group=label,**measure))
        for j,ax in enumerate(axs[i]):
            for kind,color,marker in (("SDSS","#bd461f","s"),("NSC","#294f82","o")):
                uses=f.survey.eq(kind).to_numpy()
                err=np.sqrt(f["independent_"+("ee" if j==0 else "nn")+"_mas2"].to_numpy()[uses])
                ax.errorbar(t[uses],(xy[uses,j]-model.coeff[0,j])/1000,yerr=err/1000,fmt=marker,
                            color=color,ms=3,elinewidth=.6,alpha=.7,label=kind)
            ax.plot([t.min(),t.max()],(np.array([t.min(),t.max()])-2015.5)*model.coeff[1,j]/1000,color=".25",lw=.85)
            if i==0: ax.set_title(("East","North")[j])
            if j==0: ax.set_ylabel(f"{label.capitalize()} {i+1}\nOffset (arcsec)")
            if i==len(examples)-1: ax.set_xlabel("Observation epoch (Julian year, TT)")
        if i==0: axs[i,1].legend(fontsize=7,frameon=False)
    save(fig,out,"ground_motion_trajectories")
    files=["ground_motion_trajectories.pdf","ground_motion_trajectories.png"]
    save_json(out/"archive_and_seasons.json",dict(staged=digest(w/"adoption/staged.json"),archive=lineage,
              examples=stats,figures={p:digest(out/p) for p in files},
              scope="Deterministic subset by speed and member hash. Position error bars are independent W0; seasonal/parallax estimates condition on the fitted reference and robust weights. No parallax from Gaia."))
    db.close()


if __name__=="__main__":
    if not os.environ.get("SLURM_JOB_ID"): raise SystemExit("Use NERSC Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
