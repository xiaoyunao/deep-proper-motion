"""Target measurements and independent reference-purity observables."""
from functools import lru_cache
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time

from .color_design_v26 import SITES, ALIASES
from .sdss_sas import photoobj_path


def physical_row(name):
    parts=str(name).split(":")
    if len(parts)==5 and parts[0]=="SDSS" and all(p.isdigit() for p in parts[1:]):
        return tuple(map(int,parts[1:]))
    if len(parts)==2 and parts[0]=="SDSS" and parts[1].isdigit():
        key=int(parts[1])
        if (key>>48)&2047==301:
            return (key>>32)&65535,(key>>29)&7,(key>>16)&4095,key&65535
    raise ValueError("Unresolved SDSS run/camera/field/row")


@lru_cache(maxsize=16)
def published_field(path):
    with fits.open(path,memmap=True) as f:
        data=f[1].data
        ident=pd.Index(np.array(data["ID"],dtype=np.int64))
        if not ident.is_unique:
            raise ValueError("Repeated SDSS physical row")
        out=pd.DataFrame(index=ident)
        for col in ("FLAGS","FLAGS2"):
            raw=np.asarray(data[col][:,2])
            if raw.dtype.kind not in "iu" or raw.dtype.itemsize!=4:
                raise ValueError("SDSS photoObj needs integer flag words")
            out[col.lower()]=raw.astype(np.uint32)
        for b,i in (("g",1),("r",2),("z",4)):
            out[b]=np.asarray(data["MODELMAG"][:,i],float)
            out["e"+b]=np.asarray(data["MODELMAGERR"][:,i],float)
            out["a"+b]=np.asarray(data["EXTINCTION"][:,i],float) if "EXTINCTION" in data.names else np.nan
        return out


def sdss_rows(ids,archive):
    keys=pd.DataFrame([physical_row(x) for x in ids],index=pd.Index(ids,name="detection_id"),
                      columns=["run","camcol","field","row"])
    parts=[]
    for (run,camcol,field),g in keys.groupby(["run","camcol","field"]):
        path=photoobj_path(Path(archive),(run,301,camcol,field))
        f=published_field(path)
        selected=f.loc[g.row].copy()
        selected.index=g.index
        parts.append(selected)
    return pd.concat(parts) if parts else pd.DataFrame(index=keys.index)


def target_mask(frame,early):
    native=frame[["sigma_east_mas","sigma_north_mas"]].to_numpy(float)
    valid=np.isfinite(native).all(1)&(native>0).all(1)
    valid &= np.isfinite(frame[["ra_deg","dec_deg","observation_time"]]).all(axis=1).to_numpy()
    valid &= frame.dec_deg.between(-90,90).to_numpy()
    sdss=frame.survey.eq("SDSS").to_numpy()
    late=frame.survey.eq("NSC").to_numpy()
    use=np.zeros(len(frame),bool)
    if sdss.any():
        e=early.loc[frame.loc[sdss,"detection_id"]]
        flag=e["flags"].to_numpy(np.uint32)
        flag2=e["flags2"].to_numpy(np.uint32)
        use[sdss]=((flag & 0x40004)==0)&~(((flag & 0x1000)!=0)&((flag2 & 0x1000)!=0))&frame.band[sdss].eq("r")
    flag=pd.to_numeric(frame.loc[late,"quality_flags"],errors="coerce").to_numpy(float)
    known=np.isfinite(flag)&(flag>=0)&(flag<=255)&(flag==np.floor(flag))
    use[late]=known&((np.where(known,flag,0).astype(int)&252)==0)
    return valid&use


def observing_night(frame):
    sites=frame.instrument.astype(str).str.lower().map(ALIASES).where(frame.survey.ne("SDSS"),"APO")
    longitude=sites.map({key:value[0] for key,value in SITES.items()})
    utc=Time(frame.observation_time.to_numpy(),format="mjd",scale="tt").utc.mjd
    night=pd.Series(np.floor(utc+longitude.to_numpy()/360-.5),index=frame.index).astype("Int64")
    return (sites.astype("string")+":"+night.astype("string")).where(frame.survey.ne("SDSS"),frame.exposure_id)


def locus(phot):
    mags=phot[["g","r","z"]].to_numpy()
    errors=phot[["eg","er","ez"]].to_numpy()
    ext=phot[["ag","ar","az"]].to_numpy()
    use=np.isfinite(mags+errors+ext).all(1)&(mags>10).all(1)&(mags<35).all(1)&(errors>0).all(1)&(errors<1).all(1)&(ext>=0).all(1)
    dered=mags-ext
    gr=dered[:,0]-dered[:,1]
    w=np.array([-.7,1.7,-1.])
    offset=dered@w+.17
    se=np.sqrt((errors**2)@(w**2))
    domain=use&(gr>=0)&(gr<1.2)
    return pd.DataFrame(dict(gr0=gr,gz0=dered[:,0]-dered[:,2],locus_d=offset,locus_se=se,
        locus_domain=domain,locus_compatible=domain&(abs(offset)<=np.hypot(.10,se))),index=phot.index)
