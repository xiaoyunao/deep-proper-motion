"""Bounded Gaia DR4 complement pilot in metadata-selected v2.4 sky cells."""
import argparse
from io import BytesIO
import json
import os
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen

import duckdb
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from .exposure_catalogues import coordinates
from .io import digest, save_json
from .paper_readout_v25 import BASELINE, CLOSURE

TAP="https://gea.esac.esa.int/tap-server/tap/sync"
COLS="source_id,ref_epoch,ra,dec,pmra,pmdec,pmra_error,pmdec_error,pmra_pmdec_corr,astrometric_params,unreliable_astrometry,phot_g_mean_mag,bp_rp"
RAD=180*3600/np.pi


def query(query_text):
    args=urlencode(dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=query_text))
    with urlopen(Request(TAP+"?"+args),timeout=120) as stream:
        return stream.read()


def read_cone(path, ra, dec):
    selection=f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.10f},{dec:.10f},0.27))=1"
    statement=f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE {selection}"
    proof=path.with_suffix(".json")
    if proof.exists():
        meta=json.loads(proof.read_text())
        if statement!=meta["query"] or digest(path)!=meta["sha256"]:
            raise ValueError("Changed Gaia cone cache")
    else:
        count=BytesIO(query(f"SELECT COUNT(*) AS n FROM gaiadr4.gaia_source WHERE {selection}"))
        expected=int(pd.read_csv(count).iloc[0,0])
        raw=query(statement)
        data=pd.read_csv(BytesIO(raw))
        if len(data)!=expected:
            raise ValueError("Gaia TAP count/data rows do not agree")
        draft=path.with_suffix(".tmp")
        draft.write_bytes(raw)
        draft.replace(path)
        save_json(proof,dict(query=statement,rows=expected,sha256=digest(path)))
    data=pd.read_csv(path)
    if data.source_id.duplicated().any():
        raise ValueError("Nonunique DR4 gaia_source identifier")
    return data


def select(plan):
    # Each eligible longitude band covers a different piece of the common footprint.
    entries=[]
    for e in plan["cores"]:
        west,east=e["spec"]["ra"];south,north=e["spec"]["dec"]
        if min(east-west,north-south)<.57:continue
        a=(west+east)*.5%360.;d=(south+north)*.5
        if not -60<d<65:continue
        entries.append((e["core"],a,d))
    probes=[]
    from hashlib import sha256
    for lo in np.arange(0,360,45):
        possible=[x for x in entries if lo<=x[1]<lo+45]
        if possible:
            probes.append(min(possible,key=lambda x:sha256(("dec08-dr4:"+x[0]).encode()).digest()))
    return probes


def reliable(pm):
    e,n,r=pm.pmra_error,pm.pmdec_error,pm.pmra_pmdec_corr
    largest=.5*(e**2+n**2+np.sqrt((e**2-n**2)**2+4*(e*n*r)**2))
    valid=(np.isfinite(pm[["pmra","pmdec","pmra_error","pmdec_error","pmra_pmdec_corr"]]).all(axis=1) &
           pm.astrometric_params.eq(95) & (e>0) & (n>0) & (abs(r)<1) &
           pm.unreliable_astrometry.astype(str).str.lower().isin(["false","0","f"]))
    return valid & largest.le(1.)


def match(ground, dr, radius):
    g=coordinates(ground.ra_new,ground.dec_new)
    t=coordinates(dr.ra,dr.dec)
    d,i=cKDTree(t).query(g,k=2)
    b,j=cKDTree(g).query(t,k=2)
    d,b=(2*np.arcsin(np.minimum(v/2,1))*RAD for v in (d,b))
    near=i[:,0]
    secure=(d[:,0]<=radius)&(d[:,1]-d[:,0]>.3)
    secure&=(j[near,0]==np.arange(len(g))) & (b[near,1]-b[near,0]>.3)
    has_pm=np.isfinite(dr[["pmra","pmdec"]]).all(axis=1).to_numpy()
    good=reliable(dr).to_numpy()
    return secure,secure&has_pm[near],secure&good[near]


def counts(ground, flags):
    result={}
    for lo,hi in ((0,20),(20,21),(21,22),(22,23),(23,40)):
        valid=ground.magnitude.ge(lo)&ground.magnitude.lt(hi)
        result[f"{lo}-{hi}"]=[int(valid.sum()),*[int((valid&f).sum()) for f in flags]]
    return result


def run(base, output):
    root=base/"joint"
    if digest(root/"catalogue/v22_catalogue_ownership_summary.json")!=CLOSURE:
        raise ValueError("Unfrozen source catalogue")
    plan=root/"registration/private_full_coordinate_plan.json"
    probes=select(json.loads(plan.read_text()))
    private=output/"private_gaia_dr4"
    private.mkdir(parents=True,exist_ok=True)
    published=[]
    with duckdb.connect(str(root/"catalogue/catalogue.duckdb"),read_only=True) as db:
        db.execute("set threads=4")
        for label,a,d in probes:
            gaia=read_cone(private/f"{label}.csv",a,d)
            if len(gaia)<2 or not gaia.ref_epoch.eq(2017.5).all():
                raise ValueError("Unexpected main DR4 reference epoch or cone count")
            # Match every available nearby ground competitor, then count the inner cone.
            da=.26/max(.4,np.cos(np.deg2rad(d)))
            ground=db.execute("""SELECT ra_deg,dec_deg,pm_e,pm_n,magnitude FROM accepted
                WHERE abs(dec_deg-?)<=.26 AND abs(((ra_deg-?+540)%360)-180)<=?""",[d,a,da]).fetchdf()
            ground["ra_new"] = ground.ra_deg + 2*ground.pm_e/(3600000*np.cos(np.deg2rad(ground.dec_deg)))
            ground["dec_new"] = ground.dec_deg + 2*ground.pm_n/3600000
            inner=np.linalg.norm(coordinates(ground.ra_deg,ground.dec_deg)-coordinates([a],[d])[0],axis=1)
            inside=inner <= 2*np.sin(np.deg2rad(.2)/2)
            if len(ground)<2 or not inside.any():continue
            outcomes={}
            for radius in (.7,1.):
                flags=match(ground,gaia,radius)
                outcomes[str(radius)]=counts(ground.loc[inside],tuple(x[inside] for x in flags))
            published.append(dict(ra_center_deg=a,dec_center_deg=d,matched_radii_arcsec=outcomes,
                                  ground_inner=int(inside.sum()),gaia_cone=len(gaia)))
    save_json(output/"public/v25_gaia_dr4_pilot_summary.json",dict(baseline=BASELINE,closure_sha256=CLOSURE,
        tap_table="gaiadr4.gaia_source",epoch=2017.5,registration_sha256=digest(plan),
        cells=published, columns=["ground_recommended_with_r","gaia_source_match","gaia_finite_pm","gaia_reliable_pm"],
        reliability="Main consolidated Gaia DR4 six-parameter astrometric_params=95, unreliable_astrometry false, positive PM cov and largest principal PM sigma <=1 mas/yr",
        scope="0.2 degree radius metadata-selected pilot cones; all-source Gaia auxiliary products and whole-footprint rates are outside this pilot. Ground ICRS motion propagated by 2 yr; Gaia labels enter only after frozen ground ownership.",
        slurm_job=os.environ["SLURM_JOB_ID"]))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("base",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    if not os.getenv("SLURM_JOB_ID"):
        p.error("Use a CPU allocation")
    run(a.base,a.output)
