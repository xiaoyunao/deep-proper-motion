"""Native residual-DCR geometry and identical-boundary two-axis reference regression."""
from hashlib import sha256

from astropy.time import Time
import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix, hstack, csr_matrix
from scipy.sparse.linalg import lsmr
from scipy.sparse.csgraph import connected_components

from .coordinate_metric import forward_jacobian
from .dcr_geometry import BLANCO, zenith_vectors
from .exposure_catalogues import coordinates

SITES={"APO":(-105-49/60-13/3600,32+46/60+49/3600,2788),
       "DECam":BLANCO,"90Prime":(-111.6004,31.9629,6795*.3048),
       "Mosaic3":(-111-35/60-40.80/3600,31+57/60+30.32/3600,2064.)}
ALIASES={"c4d":"DECam","decam":"DECam","k4m":"Mosaic3","mosaic3":"Mosaic3","ksb":"90Prime","90prime":"90Prime"}


def observing_geometry(frame,center):
    inst=frame.instrument.astype(str).str.strip().str.lower().map(ALIASES)
    inst=inst.where(~frame.survey.eq("SDSS"),"APO")
    name=inst.str.cat(frame.band.astype(str),sep="/")
    tan=np.full((len(frame),2),np.nan)
    am=np.full(len(frame),np.nan)
    utc=Time(frame.observation_time.to_numpy(),format="mjd",scale="tt").utc.mjd
    for site,ix in inst.groupby(inst).indices.items():
        # Interpolate the direction between adjacent integer UTC minutes.
        # Handles continuous SDSS drift scans without one frame transform per source.
        k=utc[ix]*1440
        low=np.floor(k).astype(int)
        grid=np.unique(np.r_[low,low+1])
        j=np.searchsorted(grid,low)
        zen=zenith_vectors(grid/1440.,SITES[site])
        z=zen[j]+(k-low)[:,None]*(zen[j+1]-zen[j])
        z/=np.linalg.norm(z,axis=1)[:,None]
        ra,dec=frame.ra_deg.to_numpy()[ix],frame.dec_deg.to_numpy()[ix]
        n=coordinates(ra,dec)
        rad=np.deg2rad(ra)
        east=np.stack([-np.sin(rad),np.cos(rad),np.zeros_like(rad)],axis=1)
        north=np.cross(n,east)
        cos=np.einsum("ij,ij->i",z,n)
        ok=cos>.2
        am[ix[ok]]=1/cos[ok]
        v=np.stack([(z*east).sum(axis=1),(z*north).sum(axis=1)],axis=1)
        jac=forward_jacobian(ra[ok],dec[ok],center)
        tan[ix[ok]]=np.einsum("nij,nj->ni",jac,v[ok]/cos[ok,None])
    group=frame.exposure_id.to_numpy(dtype=object).copy()
    late=frame.survey.eq("NSC").to_numpy()
    group[late]=["night-"+str(n) for n in np.floor(utc[late]).astype(int)]
    return name.to_numpy(),tan,am,group


def fold(group):
    return int.from_bytes(sha256(("v26-group:"+str(group)).encode()).digest()[:4],"big")%5


def fit(frame,xy,cov,feat,names,draw_input=None):
    """Fit reference positions and supported physical groups together with beta.

    Unsolved groups retain M0. An arbitrary gauge does not change the colour
    slopes. Require reference objects spanning at least two physical groups.
    """
    idx,refs=pd.factorize(frame.reference,sort=True)
    support=frame.groupby("group").reference.nunique()
    groups=support[support>=8].index
    member=groups.get_indexer(frame["group"])
    active=member>=0
    block=np.arange(len(frame))
    white=np.linalg.inv(np.linalg.cholesky(cov))
    origin=pd.DataFrame(xy).groupby(idx).transform("median").to_numpy()
    y=np.einsum("nij,nj->ni",white,xy-origin).ravel()
    row=[];col=[];v=[]
    for a in range(2):
        for b in range(a+1):
            row.extend([2*block+a,2*block[active]+a])
            col.extend([2*idx+b,2*(len(refs)+member[active])+b])
            v.extend([white[:,a,b],white[active,a,b]])
    off=2*(len(refs)+len(groups))
    nuisance=coo_matrix((np.concatenate(v),(np.concatenate(row),np.concatenate(col))),
                         shape=(2*len(frame),off)).tocsr()
    xp=np.einsum("nij,nj->ni",white,feat)
    typed=pd.Index(names).get_indexer(frame.kind)
    ok=(typed>=0)&active&np.isfinite(xp).all(axis=1)
    rowindex=(2*block[ok,None]+np.arange(2)).ravel()
    color=csr_matrix((xp[ok].ravel(),(rowindex,np.repeat(typed[ok],2))),shape=(len(y),len(names)))
    def regression(design):
        weight=np.ones(len(frame))
        for it in range(5):
            scale=np.repeat(np.sqrt(weight),2)
            d=design.multiply(scale[:,None]).tocsr()
            norm=np.sqrt(np.asarray(d.power(2).sum(axis=0)).ravel())
            norm[norm==0]=1
            ans=lsmr(d.multiply(1/norm).tocsr(),y*scale,atol=1e-7,btol=1e-7,maxiter=1800)
            if ans[1] not in (0,1,2,4,5):
                raise ValueError("DCR nuisance or colour solution failed to converge")
            coeff=ans[0]/norm
            res=(y-design@coeff).reshape(-1,2)
            if it<4:
                weight=np.minimum(1.,6/(4+(res**2).sum(axis=1)))
        return coeff,weight
    control,wn=regression(nuisance)
    candidate,wa=regression(hstack([nuisance,color],format="csr"))
    # A disconnected subgraph with no fixed boundary has a translation gauge.
    # Pin only those subgraphs, using the same physical NSC groups in both models.
    edge=coo_matrix((np.ones(active.sum()),(idx[active],len(refs)+member[active])),
                    shape=(len(refs)+len(groups),len(refs)+len(groups)))
    _,labels=connected_components(edge,directed=False)
    anchored=set(labels[idx[~active]])
    late=np.ones(len(groups),bool)
    if "survey" in frame:
        late=groups.isin(frame.loc[frame.survey.eq("NSC"),"group"])
    gauges=[]
    for comp in np.unique(labels[len(refs):]):
        if comp in anchored:
            continue
        gidx=np.flatnonzero(labels[len(refs):]==comp)
        refidx=np.flatnonzero(labels[:len(refs)]==comp)
        gauge=gidx[late[gidx]]
        if not len(gauge):
            gauge=gidx
        gauges.append((gidx,gauge))
        for coef in (control,candidate):
            source=coef[:2*len(refs)].reshape(-1,2)
            offsets=coef[2*len(refs):off].reshape(-1,2)
            translation=np.median(offsets[gauge],axis=0)
            offsets[gidx]-=translation
            source[refidx]+=translation
    point=(groups,control[2*len(refs):].reshape(-1,2),candidate[2*len(refs):off].reshape(-1,2),candidate[off:])
    if draw_input is None:
        return point
    from .colour_reference_draws_v26 import refit_draws
    sampled,info=refit_draws(nuisance,color,y,white,typed,ok,wn,wa,control,candidate,len(refs),draw_input)
    for delta,global_offset in zip(sampled[:2],point[1:3]):
        for gidx,gauge in gauges:
            translation=np.median(global_offset[None,gauge,:]+delta[:,gauge,:],axis=1)
            delta[:,gidx,:]-=translation[:,None,:]
    info["floating_subgraphs"]=len(gauges)
    return (*point,sampled,info)
