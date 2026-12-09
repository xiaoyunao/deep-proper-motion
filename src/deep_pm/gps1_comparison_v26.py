"""External PM comparison in preregistered sightlines of the existing footprint."""
from io import BytesIO
import json
import os
from pathlib import Path
from time import sleep
import xml.etree.ElementTree as ET

from astropy.io.votable import parse_single_table
import duckdb
import healpy as hp
import numpy as np
import pandas as pd
import requests

from .exposure_catalogues import coordinates
from .io import digest, save_json
from .gps1_transfer_v26 import MIRRORS, query
from .paper_readout_v25 import CLOSURE
from .stripe82_comparison_v24 import pair
from .spectroscopic_update_v26 import stats

COLS="objID,RA_ICRS,DE_ICRS,rmag,pmxRA,pmxDE,e_pmxRA,e_pmxDE,pmRA,pmDE,e_pmRA,e_pmDE,pmMRA,pmMDE,Flag,Nobs"
RADIUS=.35
HALO=.025


def fetch(folder, core, ra, dec):
    path=folder/(core+".parquet")
    receipt=path.with_suffix(".json")
    params=query(ra,dec,RADIUS+HALO)
    if receipt.exists():
        proof=json.loads(receipt.read_text())
        if proof["query"]!=params or digest(path)!=proof["sha256"]:
            raise ValueError("Changed GPS1+ cone or bytes")
        return pd.read_parquet(path)
    reasons=[]
    raw=folder.parent/"private_gps1_votables"/(core+".xml")
    transferred=raw.with_suffix(".json")
    choices=(["cache"] if transferred.exists() else [])+list(MIRRORS)
    for url in choices:
        try:
            if url=="cache":
                proof=json.loads(transferred.read_text())
                if proof["query"]!=params or digest(raw)!=proof["sha256"]:
                    raise ValueError("Invalid VOTable transfer receipt")
                payload=raw.read_bytes()
                endpoint=proof["endpoint"]
            else:
                response=requests.get(url+"/viz-bin/votable",params=params,timeout=(8,45))
                response.raise_for_status()
                payload=response.content
                endpoint=url
            root=ET.fromstring(payload)
            for info in root.findall(".//{*}INFO"):
                if info.attrib.get("name","").upper() in ("ERROR","QUERY_STATUS") and info.attrib.get("value","").upper()!="OK":
                    raise ValueError("VizieR error or truncated result")
            if root.find(".//{*}TABLEDATA") is None:
                raise ValueError("Schema-only VizieR response, no verified data payload")
            frame=parse_single_table(BytesIO(payload),verify="warn").to_table(use_names_over_ids=True).to_pandas()
            if len(frame)>=100000 or not set(COLS.split(","))<=set(frame.columns):
                raise ValueError("GPS1+ missing requested schema or reached row cap")
            frame=frame[COLS.split(",")]
            frame.to_parquet(path,index=False)
            save_json(receipt,dict(query=params,endpoint=endpoint,sha256=digest(path),n=len(frame)))
            return frame
        except (requests.RequestException, ValueError, ET.ParseError) as err:
            reasons.append(str(err).splitlines()[0][:180])
    raise RuntimeError(" | ".join(reasons))


def at2010(frame):
    a,d=np.deg2rad(frame[["ra","dec"]].to_numpy().T)
    direction=coordinates(frame.ra,frame.dec)
    east=np.stack((-np.sin(a),np.cos(a),np.zeros_like(a)),axis=1)
    north=np.cross(direction,east)
    v=direction-5.5*np.deg2rad(1/3600000)*(east*frame.pm_e.to_numpy()[:,None]+north*frame.pm_n.to_numpy()[:,None])
    return np.rad2deg(np.arctan2(v[:,1],v[:,0]))%360,np.rad2deg(np.arctan2(v[:,2],np.hypot(v[:,0],v[:,1])))


def run(base):
    data=base/"v2.4/joint";work=base/"v2.6"
    if digest(data/"catalogue/v22_catalogue_ownership_summary.json")!=CLOSURE:
        raise ValueError("Frozen catalogue changed")
    entries=json.loads((data/"registration/private_full_coordinate_plan.json").read_text())["cores"]
    folder=work/"private_gps1_verified"
    folder.mkdir(exist_ok=True,parents=True)
    fields=[]
    for i in np.linspace(0,len(entries)-1,128,dtype=int):
        e=entries[i]
        ra,dec=[float(np.mean(e["spec"][k])) for k in ("ra","dec")]
        if dec>-30+RADIUS+HALO:
            fields.append((e["core"],ra,dec))
    save_json(folder/"registration.json",dict(fields=fields,selection="128 evenly spaced frozen registry indices, declination within published survey",radius_deg=RADIUS,halo_deg=HALO))
    readouts=[]
    for name,ra,dec in fields:
        try:
            df=fetch(folder,name,ra,dec)
        except RuntimeError as err:
            save_json(folder/(name+".failure.json"),dict(reason=str(err)))
            if not readouts:
                raise
            continue
        vec=hp.ang2vec(ra,dec,lonlat=True)
        pix=hp.query_disc(128,vec,np.deg2rad(RADIUS+2*HALO),inclusive=True)
        readouts.append((name,vec,pix,df))
        sleep(.25)
    allpix=pd.DataFrame({"pixel128":np.unique(np.concatenate([a[2] for a in readouts]))})
    with duckdb.connect(str(data/"catalogue/catalogue.duckdb"),read_only=True) as db:
        db.execute("SET threads=4")
        db.register("wanted",allpix)
        cat=db.execute("""SELECT src,ra_deg as ra,dec_deg as dec,pm_e,pm_n,se_e,se_n,sdss_runs,joint_span,pixel128
                   FROM accepted SEMI JOIN wanted USING(pixel128)""").fetchdf()
    cat["ra"],cat["dec"]=at2010(cat)
    cat["valid"]=True
    matches=[]
    den=[]
    shifts=[]
    for name,vec,pix,df in readouts:
        g=df.rename(columns={"RA_ICRS":"ra","DE_ICRS":"dec"}).copy()
        inner=coordinates(g.ra,g.dec)@vec>=np.cos(np.deg2rad(RADIUS))
        den.extend(g.objID[inner].tolist())
        ground=cat.loc[cat.pixel128.isin(pix)].reset_index(drop=True)
        i,j=pair(g,ground)
        eligible=inner[i]
        got=g.iloc[i[eligible]].reset_index(drop=True).copy()
        m=ground.iloc[j[eligible]].reset_index(drop=True)
        got[["src","pm_e","pm_n","sdss_runs","joint_span"]]=m[["src","pm_e","pm_n","sdss_runs","joint_span"]]
        matches.append(got)
        shifted=g.copy()
        shifted["dec"]+=7/3600.
        ii,_=pair(shifted,ground)
        shifts.extend(g.iloc[ii[inner[ii]]].objID.tolist())
    joined=pd.concat(matches,ignore_index=True).drop_duplicates(["objID","src"])
    competing=joined.objID.duplicated(keep=False)|joined.src.duplicated(keep=False)
    exact=joined.loc[~competing].copy()
    exact.to_parquet(folder/"matches.parquet",index=False)
    bins={}
    for lo,hi in [(19,20),(20,21),(21,22),(22,22.5)]:
        for flag,group in exact.loc[exact.rmag.between(lo,hi,inclusive="left")].groupby("Flag"):
            for runs,subset in [("single",group.loc[group.sdss_runs==1]),("multi",group.loc[group.sdss_runs>1])]:
                sample=subset.dropna(subset=["pmxRA","pmxDE","e_pmxRA","e_pmxDE"])
                sample=sample.loc[(sample.e_pmxRA>0)&(sample.e_pmxDE>0)]
                bins[f"{lo}-{hi}/flag{flag}/{runs}"]=stats(sample.assign(
                    ours_pm_e=sample.pm_e-sample.pmxRA,ours_pm_n=sample.pm_n-sample.pmxDE))
    if not den:
        raise ValueError("No confirmed external sources across registered GPS1+ footprint")
    save_json(work/"public/v26_gps1_verified_summary.json",dict(requested_cones=len(fields),completed_cones=len(readouts),
        radius_deg=RADIUS,unique_published_parent=len(set(den)),unique_matches=len(exact),competing_pairs=int(competing.sum()),
        shifted_matches=len(set(shifts)),cross_validated_pm_differences=bins,
        definition="GPS1+ PS1 r, positions at J2010. Ground PM propagated only for identity. 0.7 arcsec reciprocal match/0.3 arcsec margin. Includes shared SDSS by Flag. Counts describe queried cones.",
        job=os.environ["SLURM_JOB_ID"]))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
