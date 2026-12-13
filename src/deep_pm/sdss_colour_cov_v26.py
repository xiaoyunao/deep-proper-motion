"""Recover paired r-i/g-i uncertainties from an individual published SDSS scan."""
from functools import lru_cache
from pathlib import Path

from astropy.io import fits
import numpy as np
import pandas as pd


@lru_cache(maxsize=12)
def field_colours(path):
    with fits.open(path, memmap=True) as hdus:
        rows=hdus[1].data
        ids=np.array(rows["ID"],dtype=int)
        mag=np.array(rows["PSFMAG"][:,1:4],dtype=float)
        error=np.array(rows["PSFMAGERR"][:,1:4],dtype=float)
    index=pd.Index(ids)
    if not index.is_unique:
        raise ValueError("Ambiguous physical SDSS row")
    return index,mag,error


def measured_colours(ids, archive):
    groups={}
    for name in sorted(set(ids)):
        parts=str(name).split(":")
        if len(parts)==5 and parts[0]=="SDSS" and all(v.isdigit() for v in parts[1:]):
            run,camcol,field,row=map(int,parts[1:])
        elif len(parts)==2 and parts[0]=="SDSS" and parts[1].isdigit():
            objid=int(parts[1])
            if ((objid>>48)&2047)!=301:
                continue
            run,camcol,field,row=(objid>>32)&65535,(objid>>29)&7,(objid>>16)&4095,objid&65535
        else:
            continue
        if run and 1<=camcol<=6:
            groups.setdefault((run,camcol,field),[]).append((name,row))
    data=[]
    for (run,camcol,field),targets in groups.items():
        path=Path(archive)/"photoObj"/"301"/str(run)/str(camcol)/f"photoObj-{run:06d}-{camcol}-{field:04d}.fits"
        if not path.is_file():
            continue
        index,mag,error=field_colours(path)
        take=index.get_indexer([row for _,row in targets])
        if (take<0).any():
            raise ValueError("Absent physical row in an identified SDSS field")
        for (name,_),m,e in zip(targets,mag[take],error[take]):
            if np.isfinite(m+e).all() and ((m>10)&(m<35)&(e>0)&(e<2)).all():
                g,r,i=m
                vg,vr,vi=e**2
                data.append((name,r-i,g-i,vr+vi,vg+vi,vi))
    columns=["detection_id","ri","gi","var_ri","var_gi","cov_ri_gi"]
    table=pd.DataFrame(data,columns=columns).set_index("detection_id")
    # With no measured colours the default object dtype breaks covariance
    # propagation in NSC-only chunks. Keep absence as numeric NaN on join.
    return table if data else table.astype(float)


def source_colour_draws(measurements, rng, draws=48):
    """Perturb each actual scan once and share its perturbation across all visits."""
    cols=["ri","gi","var_ri","var_gi","cov_ri_gi"]
    values=measurements.loc[:,cols].dropna().to_numpy()
    if not len(values):
        return None
    center=values[:,:2]
    cov=np.stack([values[:,2],values[:,4],values[:,4],values[:,3]],axis=1).reshape(-1,2,2)
    L=np.linalg.cholesky(cov)
    perturbed=center[None,:,:]+np.einsum("nij,dnj->dni",L,rng.normal(size=(draws,len(values),2)))
    return np.median(center,axis=0),np.median(perturbed,axis=1)


def photometry_response(obs, vectors, coefficients, active, h, rng, catalog):
    """Return paired scan colour draws propagated through a source's frozen estimator."""
    early = obs.loc[obs.survey.eq("SDSS"),"detection_id"]
    valid = catalog.reindex(early)
    samples = source_colour_draws(valid, rng)
    if samples is None:
        return None
    center, values = samples
    component = np.where(obs.survey.eq("SDSS"),0,1)
    # The same perturbation in the object's colour goes into every supported
    # exposure of the corresponding survey.
    sensitivity = np.zeros((4,2))
    for k in (0,1):
        keep = active & (component == k)
        if keep.any():
            sensitivity[:,k] = -np.einsum("pni,ni,n->p", h[:,keep], vectors[keep], coefficients[keep])
    return (values-center) @ sensitivity.T
