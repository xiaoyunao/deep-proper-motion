"""Read the closed production master once for shared-sample validation."""
import argparse
import os
from pathlib import Path
from tempfile import mkdtemp
from time import monotonic

import duckdb
import healpy as hp
import numpy as np
import pandas as pd
import pyarrow as pa
from scipy.spatial import cKDTree

from . import footprint_qso_v24 as matcher
from .alias_closure_v25 import literal
from .exposure_catalogues import coordinates, inside
from .gps1_comparison_v26 import at2010
from .io import digest, save_json
from .mode_validation_v26 import spectral_parent
from .production_closure_v27 import scope_dir
from .reference_visits_v26 import read
from .stripe82_comparison_v24 import PAIR_STATES, binomial, pair
from .transfer_statistics_v27 import metrics, safe

R_EDGES=[20,21,22,22.5,23,23.5]
PAIRED_R_EDGES=[20,21,22,23,23.5]
VARIANCE_TAGS=("sdss","nsc","floor","shared_reference")


def science_projection(source,staged=False):
    fields=["c.physical_id", "c.ra_deg", "c.dec_deg", "c.pm_e", "c.pm_n", "c.mode", "c.r", "c.status",
            "c.dominant_group", "c.span_years", "sqrt(c.cov4[6]) AS se_e", "sqrt(c.cov4[16]) AS se_n",
            "list_contains(c.source_flags,'bounded_motion_candidate') AS bounded_motion"]
    roles="k" if staged else "c"
    fields.extend(f"{roles}.{name}" for name in ("reference_used","holdout_reference","reference_count"))
    fields.extend(f"c.{tag}_var[{i}]/c.cov4[{diag}] AS {tag}_{i}"
                  for i,diag in ((1,6),(2,16)) for tag in VARIANCE_TAGS)
    join="JOIN science_keys k USING(physical_id,origin)" if staged else ""
    return f"SELECT {','.join(fields)} FROM {source} c {join}"


def scientific_readout(db,entries,closure,parent):
    """Build a narrow, receipt-bound projection of the one adopted catalogue."""
    output=closure/"science-readback"
    output.mkdir(exist_ok=True)
    binding=dict(closure=digest(closure/"receipt.json"),code=digest(Path(__file__)))
    marker=output/"inputs.json"
    if marker.exists() and read(marker)!=binding:
        raise ValueError("Scientific readout belongs to a different closure or implementation")
    if not marker.exists():
        save_json(marker,binding)
    key_marker=output/"key_partitions.json"
    if not key_marker.exists():
        dest=Path(mkdtemp(prefix="keys-",dir=output))/"parts"
        db.execute(f"""COPY (SELECT p.physical_id,p.origin,
              coalesce(r.used_reference,false) AS reference_used,coalesce(r.held_reference,false) AS holdout_reference,
              coalesce(r.reference_count,0) AS reference_count,hash(p.origin)%32 AS bucket
              FROM picked p ANTI JOIN unresolved USING(key_id) ANTI JOIN subset_alias USING(key_id)
              LEFT JOIN calibration_roles r USING(key_id) WHERE NOT p.inconsistent)
              TO {literal(dest)} (FORMAT PARQUET,PARTITION_BY(bucket),COMPRESSION ZSTD)""")
        save_json(key_marker,{str(p.relative_to(output)):digest(p) for p in sorted(dest.glob("*/*.parquet"))})
    keys=read(key_marker)
    if not keys or any(digest(output/p)!=v for p,v in keys.items()):
        raise ValueError("Changed readout key partitions")
    source_dir=closure.parent/"origins"
    db.register("science_origin_names",pa.table({"origin":[e["core"] for e in entries]}))
    files={}
    for origin,bucket in db.sql("SELECT origin,hash(origin)%32 AS bucket FROM science_origin_names").fetchall():
        files.setdefault(bucket,[]).append(str(source_dir/(origin+".parquet")))
    db.unregister("science_origin_names")
    readouts=[]
    for folder in sorted({(output/p).parent for p in keys}):
        bucket=int(folder.name.split("=",1)[1])
        target=output/f"{bucket}.parquet"
        receipt=target.with_suffix(".json")
        if receipt.exists():
            if digest(target)!=read(receipt)["sha256"]:
                raise ValueError("Changed completed scientific readout partition")
        else:
            partial=target.with_suffix(".part")
            db.execute(f"CREATE OR REPLACE TEMP VIEW science_keys AS FROM read_parquet({literal(folder/'*.parquet')})")
            origins=",".join(map(literal,files[bucket]))
            db.execute(f"CREATE OR REPLACE TEMP VIEW science_origin_rows AS FROM read_parquet([{origins}])")
            projection=science_projection("science_origin_rows",staged=True)
            db.execute(f"COPY ({projection}) TO {literal(partial)} (FORMAT PARQUET,COMPRESSION ZSTD)")
            partial.replace(target)
            save_json(receipt,dict(sha256=digest(target)))
            print(f"Scientific readout bucket {bucket} signed",flush=True)
        readouts.append(str(target))
    paths=",".join(map(literal,readouts))
    db.execute(f"CREATE OR REPLACE TEMP VIEW science_master AS FROM read_parquet([{paths}])")
    if db.sql("SELECT count(*) FROM science_master").fetchone()[0]!=parent["summary"]["master"]:
        raise ValueError("Scientific readout changed the adopted physical source count")


def science_stats(e,n):
    values=np.column_stack((e,n))
    values=values[np.isfinite(values).all(axis=1)]
    if len(values)<5:
        return dict(n=len(values))
    a=metrics(values)
    return dict(n=len(values),median=safe(a[:2]),nmad=safe(a[2:4]),radial_p68=float(a[4]),
                tail=binomial(int((np.linalg.norm(values,axis=1)>20).sum()),len(values)))


def map_stats(frame,seed):
    values=[]
    frame=frame.loc[np.isfinite(frame.pm_e+frame.pm_n)].copy()
    if not len(frame):
        return values
    frame["cell"]=hp.ang2pix(16,frame.ra.to_numpy(),frame.dec.to_numpy(),lonlat=True)
    rng=np.random.default_rng(seed)
    for (pix,mag),part in frame.groupby(["cell","bin"],observed=True):
        a,d=hp.pix2ang(16,int(pix),lonlat=True)
        motion=part[["pm_e","pm_n"]].to_numpy()
        blocks=list(part.groupby("dominant_group").indices.values())
        info=dict(pixel=int(pix),mag=str(mag),ra=float(a),dec=float(d),groups=len(blocks))
        if len(blocks)<5 or len(part)<30:
            values.append(dict(info,n=len(part),interval=None))
            continue
        chosen=rng.integers(0,len(blocks),size=(160,len(blocks)))
        med=[np.median(motion[np.concatenate([blocks[k] for k in draw])],axis=0) for draw in chosen]
        interval=np.quantile(med,[.025,.975],axis=0).tolist()
        norm=abs(motion/part[["se_e","se_n"]].to_numpy())
        values.append(dict(info,interval=interval,cover1=(norm<=1).mean(axis=0).tolist(),cover2=(norm<=2).mean(axis=0).tolist(),
                           **science_stats(*motion.T)))
    return values


def conditions(frame):
    output=[]
    bins=pd.cut(frame.r,PAIRED_R_EDGES,right=False)
    for (mag,mode),part in frame.groupby([bins,"mode"],observed=True):
        complete=part.dropna(subset=["xiao_pm_e","xiao_pm_n","nsc_pm_e","nsc_pm_n","pm_e","pm_n"])
        our=science_stats(part.pm_e,part.pm_n)
        comparison=dict(adopted=science_stats(complete.pm_e,complete.pm_n),
                        xiao=science_stats(complete.xiao_pm_e,complete.xiao_pm_n),
                        nsc=science_stats(complete.nsc_pm_e,complete.nsc_pm_n))
        output.append(dict(magnitude=str(mag),mode=mode,all_matches=our,strict_three=comparison))
    return output


def strict_qso(frame):
    common=frame.dropna(subset=["xiao_pm_e","xiao_pm_n","nsc_pm_e","nsc_pm_n","pm_e","pm_n"]).copy()
    common["bin"]=pd.cut(common.r,PAIRED_R_EDGES,right=False)
    common["cell"]=hp.ang2pix(32,common.ra.to_numpy(),common.dec.to_numpy(),lonlat=True)
    bins=[]
    maps=[]
    for mag,part in common.groupby("bin",observed=True):
        bins.append(dict(magnitude=str(mag),n=len(part),
                         adopted=science_stats(part.pm_e,part.pm_n),
                         xiao=science_stats(part.xiao_pm_e,part.xiao_pm_n),
                         nsc=science_stats(part.nsc_pm_e,part.nsc_pm_n)))
        for pix,g in part.groupby("cell"):
            if len(g)<30:
                continue
            a,d=hp.pix2ang(32,int(pix),lonlat=True)
            p68=float(np.quantile(np.hypot(g.pm_e,g.pm_n),.68))
            baselines={key:float(np.quantile(np.hypot(g[key+"_pm_e"],g[key+"_pm_n"]),.68))
                       for key in ("xiao","nsc")}
            maps.append(dict(pixel=int(pix),mag=str(mag),n=len(g),ra=float(a),dec=float(d),
                             groups=int(g.dominant_group.nunique()),p68=p68,baselines=baselines,
                             improvement_pct={k:100*(1-p68/v) if v else None for k,v in baselines.items()}))
    return dict(magnitude=bins,spatial=maps)


def spectra(db,base,workers):
    sky,eligible=spectral_parent(base)
    matcher._TREE=cKDTree(coordinates(sky.ra,sky.dec))
    candidates=[]
    sql="""SELECT physical_id AS external,ra_deg AS ra,dec_deg AS dec,pm_e,pm_n,mode,r,
              se_e,se_n,reference_used,reference_count,
              dominant_group,
              pm_e IS NOT NULL AND NOT reference_used AND reference_count<=1 AS valid
           FROM science_master"""
    for b in db.execute(sql).fetch_record_batch(200000):
        x=matcher.candidates(b.to_pandas(),.5,workers=workers)
        if len(x):
            candidates.append(x)
    parent=eligible.merge(matcher.unique(pd.concat(candidates,ignore_index=True),False),on="q",validate="one_to_one") if candidates else pd.DataFrame()
    if len(parent):
        parent["bin"]=pd.cut(parent.r,R_EDGES,right=False)
    return parent


def box_positions(db,ra,dec,halo):
    w,e,s,n=ra[0]-halo,ra[1]+halo,dec[0]-halo,dec[1]+halo
    return db.execute("""SELECT physical_id,ra_deg AS ra,dec_deg AS dec,pm_e,pm_n,
                       mode,r,pm_e IS NOT NULL AS valid FROM stellar_positions
                       WHERE ((ra_deg-?)%360+360)%360<? AND dec_deg>=? AND dec_deg<=?""",[w,e-w,s,n]).fetchdf()


def stars_result(stars, catalogue, shifted, external_columns, magnitude):
    i,j,detail=pair(stars,catalogue,diagnostics=True)
    output=stars.copy()
    output["matched"]=False
    output.loc[output.index[i],"matched"]=True
    output["mode"]="absent"
    output["dm_e"]=np.nan
    output["dm_n"]=np.nan
    output["adopted_e"]=np.nan
    output["adopted_n"]=np.nan
    output["ground_id"]=pd.Series(None,index=output.index,dtype=object)
    output.loc[output.index[i],"mode"]=catalogue.iloc[j]["mode"].to_numpy()
    output.loc[output.index[i],"ground_id"]=catalogue.iloc[j].physical_id.to_numpy()
    for tag,index,name in zip(("e","n"),("pm_e","pm_n"),external_columns):
        output.loc[output.index[i],"adopted_"+tag]=catalogue.iloc[j][index].to_numpy()
        output.loc[output.index[i],"dm_"+tag]=catalogue.iloc[j][index].to_numpy()-stars.iloc[i][name].to_numpy()
    output["shifted"]=False
    k,_=pair(shifted,catalogue)
    output.loc[output.index[k],"shifted"]=True
    output["state"]=detail
    output["bin"]=pd.cut(output[magnitude],R_EDGES,right=False)
    return output


def one_external_identity(frame,key):
    repeats=frame[frame[key].duplicated(keep=False)]
    disagreements=repeats.groupby(key).ground_id.nunique(dropna=False)
    kept=frame.drop_duplicates(key).copy()
    reused=kept.matched&kept.ground_id.duplicated(keep=False)
    conflict=kept[key].isin(disagreements[disagreements>1].index)|reused
    kept.loc[conflict,"matched"]=False
    kept.loc[conflict,"mode"]="absent"
    kept.loc[conflict,["dm_e","dm_n","adopted_e","adopted_n"]]=np.nan
    kept.loc[conflict,"state"]=len(PAIR_STATES)
    return kept


def hlc_opportunities(base):
    f=base/"v2.6/closure/all-owners/private_hlc_increment.parquet"
    v=read(base/"v2.6/public/v26_stripe82_all_owners_summary.json")
    if digest(f)!=v["private_pairs"]:
        raise ValueError("Changed HLC opportunity set")
    targets=pd.read_parquet(f,columns=["identity","ra","dec"])
    path=base/"v2.4/joint/assessment/s82/private_pairs.parquet"
    if digest(path)!=v["hlc"]:
        raise ValueError("Changed HLC competing-identity set")
    stars=pd.read_parquet(path,columns=["identity","r","ra","dec","pm_e","pm_n",
                                       "xiao_e","xiao_n","nsc_e","nsc_n"])
    if stars.identity.duplicated().any() or targets.identity.duplicated().any() or not targets.identity.isin(stars.identity).all():
        raise ValueError("HLC opportunity and competing identities do not close")
    return targets,stars


def stellar_positions(db,stars,gps_entries,source="master"):
    bounds=[(e["spec"]["ra"],e["spec"]["dec"],.018) for e in gps_entries]
    if len(stars):
        bounds.append(((0.,360.),(stars.dec.min(),stars.dec.max()),.011))
    fields=["ra_start","ra_width","dec_start","dec_stop"]
    windows=pa.Table.from_pylist([
        dict(zip(fields,(a-h,b-a+2*h,c-h,d+h))) for (a,b),(c,d),h in bounds
    ],schema=pa.schema([(k,pa.float64()) for k in fields]))
    db.register("external_footprints",windows)
    # Scan the wide master only once for both external stellar controls.
    db.execute(f"""CREATE TEMP TABLE stellar_positions AS
      SELECT physical_id,ra_deg,dec_deg,pm_e,pm_n,mode,r FROM {source} c
      WHERE EXISTS (SELECT 1 FROM external_footprints w
                    WHERE c.dec_deg BETWEEN w.dec_start AND w.dec_stop
                    AND ((c.ra_deg-w.ra_start)%360+360)%360<w.ra_width)""")
    db.unregister("external_footprints")


def hcoords(db,stars,eligible):
    out=[]
    for segment in np.unique(np.floor(eligible.ra).to_numpy(int)):
        candidate=stars.loc[abs((stars.ra-segment-.5+180)%360-180)<.51].reset_index(drop=True)
        if not len(candidate):
            continue
        sky=box_positions(db,(segment,segment+1),(candidate.dec.min(),candidate.dec.max()),.011)
        shifted=candidate.assign(ra=(candidate.ra+7/3600)%360)
        matched=stars_result(candidate,sky,shifted,("pm_e","pm_n"),"r")
        out.append(matched.loc[np.floor(matched.ra).eq(segment)])
    if not out:
        return pd.DataFrame()
    result=pd.concat(out,ignore_index=True)
    result=result[result.identity.isin(eligible.identity)]
    if len(result)!=len(eligible) or result.identity.duplicated().any():
        raise ValueError("The HLC recovery readout changed its opportunity denominator")
    return one_external_identity(result,"identity")


def gps_registration(base,entries):
    folder=base/"v2.6/private_gps1_verified"
    registered={r[0]:r[1:] for r in read(folder/"registration.json")["fields"]}
    stripe={p.stem for p in (base/"v2.5/private_s82_exit").glob("*.parquet")}
    return folder,registered,[e for e in entries if e["core"] in registered and e["core"] not in stripe and
                             (folder/(e["core"]+".parquet")).is_file()]


def gpscoords(db,base,folder,registered,entries):
    if not entries:
        return pd.DataFrame()
    from .gps_increment_v26 import RADIUS
    from .footprint_counts_v25 import inside as support_inside, support_mask
    mask,_=support_mask(base/"v2.4/joint")
    out=[]
    for e in entries:
        core=e["core"]
        path=folder/(core+".parquet")
        if digest(path)!=read(path.with_suffix(".json"))["sha256"]:
            raise ValueError("Changed GPS1+ opportunity footprint")
        g=pd.read_parquet(path).rename(columns={"RA_ICRS":"ra","DE_ICRS":"dec"})
        within=coordinates(g.ra,g.dec)@hp.ang2vec(*registered[core],lonlat=True)>=np.cos(np.deg2rad(RADIUS))
        within &= inside(g.ra,g.dec,e["spec"],halo=-.005)&support_inside(mask,g.ra,g.dec)
        sky=box_positions(db,e["spec"]["ra"],e["spec"]["dec"],.018)
        if len(sky):
            finite=sky.valid.to_numpy()
            a,d=at2010(sky.loc[finite])
            sky.loc[finite,"ra"],sky.loc[finite,"dec"]=a,d
        classified=stars_result(g,sky,g.assign(dec=g.dec+7/3600),("pmxRA","pmxDE"),"rmag")
        out.append(classified.loc[within])
    if not out:
        return pd.DataFrame()
    return one_external_identity(pd.concat(out,ignore_index=True),"objID")


def stellar_stats(frame,mag):
    if not len(frame):
        return []
    output=[]
    for value,g in frame.groupby("bin",observed=True):
        outcomes=dict(zip(PAIR_STATES+("overlapping_footprint_competition",),
                          np.bincount(g.state.to_numpy(),minlength=len(PAIR_STATES)+1).tolist()))
        row=dict(magnitude=str(value),opportunities=len(g),recover=binomial(g.matched.sum(),len(g)),
                           shifted=binomial(g.shifted.sum(),len(g)),
                           identity_outcomes=outcomes,
                           modes={k:science_stats(v.dm_e,v.dm_n) for k,v in g[g.matched].groupby("mode")},
                           all_matched=science_stats(g.dm_e,g.dm_n))
        if "xiao_e" in g:
            common=g.loc[g.matched].dropna(subset=["xiao_e","xiao_n","nsc_e","nsc_n"])
            row["strict_three"]=dict(n=len(common),adopted=science_stats(common.dm_e,common.dm_n),
                xiao=science_stats(common.xiao_e-common.pm_e,common.xiao_n-common.pm_n),
                nsc=science_stats(common.nsc_e-common.pm_e,common.nsc_n-common.pm_n))
        output.append(row)
    return output


def density(frame,x,y,xe,ye):
    g=frame[[x,y]].dropna()
    a,b=g.to_numpy().T
    counts=np.histogram2d(a,b,bins=[xe,ye])[0].astype(int)
    points=[]
    for left,right in zip(xe[:-1],xe[1:]):
        z=b[(a>=left)&(a<right)]
        if len(z)>=30:
            median=np.median(z)
            points.append([(left+right)/2,median,1.4826*np.median(abs(z-median)),len(z)])
    return dict(n=len(g),density=counts,trend=points,x_edges=xe,y_edges=ye)


def stellar_density(stars,mag):
    if not len(stars):
        return {}
    sample=stars[stars[mag].between(21,23.5,inclusive="left") & stars.matched].copy()
    for axis in ("e","n"):
        sample["external_"+axis]=sample["adopted_"+axis]-sample["dm_"+axis]
    edges=np.arange(-45.,46.,1.)
    return {axis:dict(paired=density(sample,"adopted_"+axis,"external_"+axis,edges,edges),
                      residual=density(sample,"adopted_"+axis,"dm_"+axis,edges,edges))
            for axis in ("e","n")}


def run(base,scope,workers):
    start=monotonic()
    root=base/"v2.7/main-production"
    closure=scope_dir(root,scope)
    parent=read(closure/"receipt.json")
    archive=closure/"master.duckdb"
    if digest(archive)!=parent["duckdb_sha"]:
        raise ValueError("Changed signed master")
    entries=read(base/"v2.4/joint/registration/private_full_coordinate_plan.json")["cores"]
    entries=[e for e in entries if e["core"] in parent["binding"]["inputs"]]
    with duckdb.connect(str(archive),read_only=True) as db:
        db.execute("SET threads=?",[32 if scope=="complete" else 12])
        db.execute("SET memory_limit=?",["175GB" if scope=="complete" else "52GB"])
        db.execute("SET temp_directory=?",[os.environ["TMPDIR"]])
        if scope=="complete":
            scientific_readout(db,entries,closure,parent)
        else:
            db.execute(f"CREATE TEMP VIEW science_master AS {science_projection('master')}")
        checkpoint=monotonic()
        spec=spectra(db,base,workers)
        spectral_scan=monotonic()-checkpoint
        print(f"Spectral matching finished in {spectral_scan:.1f} seconds",flush=True)
        galaxies=db.sql("""SELECT ra_deg AS ra,dec_deg AS dec,pm_e,pm_n,
                        se_e,se_n,dominant_group,'all' AS bin
                  FROM science_master WHERE holdout_reference AND NOT reference_used AND reference_count=1 AND pm_e IS NOT NULL""").fetchdf()
        query=[f"approx_quantile({tag}_{ind},.5) AS {tag}_{ind}" for ind in (1,2) for tag in VARIANCE_TAGS]
        variance=db.sql(f"""SELECT mode, floor(r*2)/2 AS lower_r,count(*) AS n,{','.join(query)}
                       FROM science_master WHERE pm_e IS NOT NULL GROUP BY ALL""").fetchdf()
        checkpoint=monotonic()
        opportunities,stars=hlc_opportunities(base)
        eligible=opportunities[matcher.owns_spectrum(opportunities,entries)]
        folder,registered,gps_entries=gps_registration(base,entries)
        stellar_positions(db,stars if len(eligible) else stars.iloc[:0],gps_entries,"science_master")
        hlc=hcoords(db,stars,eligible)
        gps=gpscoords(db,base,folder,registered,gps_entries)
        stellar_scan=monotonic()-checkpoint
        high_motion=db.sql("""SELECT status,count(*) n FROM science_master
                       WHERE bounded_motion GROUP BY 1""").fetchdf().to_dict("records")
        time_map=db.sql("""SELECT floor(ra_deg)::INT a,floor(dec_deg)::INT d,
                          count(*) n,approx_quantile(span_years,.5) AS span
                          FROM science_master WHERE pm_e IS NOT NULL AND span_years IS NOT NULL
                          GROUP BY 1,2 HAVING count(*)>=30 ORDER BY 1,2""").fetchall()
    if len(spec):
        qso=dict(known_r=int(spec.r.notna().sum()),unknown_r=int(spec.r.isna().sum()),
                 strata=conditions(spec),spatial=map_stats(spec,5637434),strict_three=strict_qso(spec))
        m_edges=np.arange(20,23.51,.05)
        y_edges=np.arange(-40,40.1,1.)
        for axis in ["e","n"]:
            frame=spec.loc[np.isfinite(spec.r+spec["pm_"+axis])]
            qso[axis+"_density"]=density(frame,"r","pm_"+axis,m_edges,y_edges)
        qso["r_edges"]=m_edges
        qso["pm_edges"]=y_edges
    else:
        qso=dict(known_r=0,unknown_r=0,strata=[],spatial=[])
    for label,f,mag in [("HLC",hlc,"r"),("GPS1+",gps,"rmag")]:
        if len(f):
            f.drop(columns=["bin"]).to_parquet(closure/("private_"+label+"_pairs.parquet"),index=False)
    if len(spec):
        spec.drop(columns=["bin"]).to_parquet(closure/"private_spectra.parquet",index=False)
    save_json(base/"v2.7/public"/f"v27_production_science_{scope}_summary.json",dict(
        closure=digest(closure/"receipt.json"), qso=qso, held_galaxy=map_stats(galaxies,5637435),
        galaxy_total=len(galaxies),variance=variance.astype(object).where(variance.notna(),None).to_dict("records"),hlc=stellar_stats(hlc,"r"),
        gps=stellar_stats(gps,"rmag"),stellar_density={"HLC":stellar_density(hlc,"r"),"GPS1+":stellar_density(gps,"rmag")},
        cached_bounded_motion=high_motion,time_map=time_map,elapsed_seconds=monotonic()-start,origins=len(entries),
        timings=dict(spectral_scan=spectral_scan,stellar_scan=stellar_scan),
        scope="Same adopted physical catalogue. Galaxy roles are direct admitted-reference identities. QSO r is source observed r. "
              "HLC and GPS1+ keep external magnitude and historical footprint, shared SDSS input and shifted controls. "
              "Map intervals resample the real group with maximum fitted slope influence."))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use NERSC Slurm")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("scope",choices=["ready","complete","detached"])
    p.add_argument("--workers",type=int,default=12)
    a=p.parse_args()
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",a.scope,a.workers)
