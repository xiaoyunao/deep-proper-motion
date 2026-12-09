"""Count separate SDSS physical scans at each GPS1+ validation position."""
from collections import defaultdict

from astropy.io import fits
import numpy as np
from scipy.spatial import cKDTree

from .exposure_catalogues import coordinates
from .footprint_raster_v24 import sdss_geometry, sdss_window_mask
from .io import digest, save_json
from .reference_visits_v26 import read
from .spectroscopic_update_v26 import stats
from .stripe82_comparison_v24 import binomial


def run(base,sample):
    work=base/"v2.6"
    path=base/"cache/window_flist.fits"
    sha=digest(path)
    if sha!=read(base/"v2.4/s82-opportunity/early-00.json")["ticket"]["geometry"]:
        raise ValueError("Changed native SDSS scan windows")
    sky=coordinates(sample.ra,sample.dec)
    tree=cKDTree(sky)
    centers=sample.groupby("core")[["ra","dec"]].first()
    centers=coordinates(centers.ra,centers.dec)
    # The first star in each cone need not be at its centre. Bound the true
    # search radius from that star using all of its registered opportunities.
    core_index=sample.groupby("core",sort=True).ngroup().to_numpy()
    radius=np.max(np.linalg.norm(sky-centers[core_index],axis=1))
    cone=cKDTree(centers)
    hits=defaultdict(list)
    with fits.open(path,memmap=True) as hdus:
        data=hdus[1].data
        for k in range(0,len(data),20000):
            block=data[k:k+20000]
            fields=block[sdss_window_mask(block,301)]
            if not len(fields):
                continue
            c,edges,cuts,r,_,ok=sdss_geometry(fields)
            valid=np.flatnonzero(ok)
            nearby=cone.query(c[valid])[0]<=2*np.sin(r[valid]/2)+radius+1.e-9
            for j in valid[nearby]:
                ix=np.asarray(tree.query_ball_point(c[j],2*np.sin(r[j]/2)+1.e-9),dtype=int)
                if len(ix):
                    ix=ix[np.all(sky[ix]@edges[j].T>=cuts[j]-1.e-12,axis=1)]
                    if len(ix):
                        hits[int(fields["RUN"][j])].append(ix)
    runs=np.zeros(len(sky),int)
    for parts in hits.values():
        runs[np.unique(np.concatenate(parts))]+=1
    bins={}
    for lo,hi in [(20,21),(21,22),(22,22.5)]:
        for label,mask in (("zero",runs==0),("one",runs==1),("multiple",runs>1)):
            g=sample.loc[mask & sample.rmag.between(lo,hi,inclusive="left")]
            if not len(g):
                continue
            use=g.kind.isin(["original","long_increment"])
            good=g.e_pmxRA.gt(0)&g.e_pmxDE.gt(0)
            bins[f"{lo}-{hi}/{label}"]=dict(n=len(g),original=binomial(g.original_only_test.sum(),len(g)),
                expanded=binomial(use.sum(),len(g)),added=int(g.kind.eq("long_increment").sum()),
                shifted=int(g.shifted.sum()),pm_difference={k:stats(v.dropna(subset=["ours_pm_e","ours_pm_n"]))
                for k,v in g[good&use].groupby("kind")})
    save_json(work/"public/v26_gps_scan_recovery_summary.json",dict(native_scan=sha,
        input=digest(work/"public/v26_gps_ordinary_recovery_summary.json"),unique_opportunities=len(sample),
        runs=len(hits),bins=bins,scope="Distinct native DR17 rerun 301 physical runs at each fixed GPS1+ J2010 position in the frozen opportunity sample. Adjacent fields and camcols sharing a run count once. Geometric opportunity, independent of measured source PM and fit membership."))
