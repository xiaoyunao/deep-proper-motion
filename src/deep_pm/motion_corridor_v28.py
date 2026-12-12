"""Propagate a ground tracklet to each actual detected epoch, on the unit sphere."""
import numpy as np
from scipy.spatial import cKDTree

MAS = 180 / np.pi * 3600000


def axes(ra, dec):
    a, d = np.deg2rad(ra), np.deg2rad(dec)
    u = np.column_stack((np.cos(a)*np.cos(d), np.sin(a)*np.cos(d), np.sin(d)))
    e = np.column_stack((-np.sin(a), np.cos(a), np.zeros_like(a)))
    return u, e, np.cross(u, e)


def position_covariance(cov4, dt):
    """First-order tangent-plane covariance at the measured epoch, in mas²."""
    p, v = [0, 2], [1, 3]
    t = np.asarray(dt)[:, None, None]
    cross = cov4[:, p][:, :, v]
    return cov4[:, p][:, :, p] + t*(cross+cross.transpose(0,2,1)) + t*t*cov4[:, v][:, :, v]


def candidates(ra, dec, epoch, pm_e, pm_n, cov4, visits, offset, reference_cov):
    """Return all candidates inside the covariance corridor, including competitors.

    visits contains calibrated sky positions and TT Julian years. offset is a
    frozen control displacement in local east/north mas. Bins only accelerate
    search. Each final residual and covariance is evaluated at the actual time.
    """
    sv, east, north = axes(ra, dec)
    rate = (pm_e[:,None]*east + pm_n[:,None]*north)/MAS
    shift = (offset[0]*east+offset[1]*north)/MAS
    dv, de, dn = axes(visits[:,0], visits[:,1])
    t = visits[:,2]
    found = []
    # At most 2 arcsec/yr times half a year in the coarse time box.
    for year in np.unique(np.floor(t)):
        sel = np.flatnonzero(np.floor(t) == year)
        center = sv + shift + (year+.5-epoch)[:,None]*rate
        center /= np.linalg.norm(center,axis=1)[:,None]
        # Maximum four-sigma angular gate under the proposal-information limits.
        rad = (1001 + 4*np.sqrt(1500**2 + 1500**2 + 500**2 + 50**2) + 5)/MAS
        groups = cKDTree(dv[sel]).query_ball_point(center,rad)
        lens = np.fromiter(map(len,groups),dtype=int)
        if not lens.any():
            continue
        s = np.repeat(np.arange(len(sv)),lens)
        j = sel[np.concatenate([g for g in groups if len(g)])]
        dt = t[j]-epoch[s]
        pred = sv[s]+shift[s]+dt[:,None]*rate[s]
        pred /= np.linalg.norm(pred,axis=1)[:,None]
        diff = dv[j]-pred
        residual=np.stack(((diff*east[s]).sum(1),(diff*north[s]).sum(1)),axis=1)*MAS
        prop=position_covariance(cov4[s],dt)
        # Transport the detection error ellipse into the seed basis.
        src=np.stack((east[s],north[s]),axis=1)
        dest=np.stack((de[j],dn[j]),axis=1)
        rot=src @ dest.transpose(0,2,1)
        native=np.zeros((len(j),2,2))
        native[:,0,0]=visits[j,3]**2+50**2
        native[:,1,1]=visits[j,4]**2+50**2
        total=prop+rot @ (native+reference_cov[j]) @ rot.transpose(0,2,1)
        det=total[:,0,0]*total[:,1,1]-total[:,0,1]**2
        info=(np.linalg.eigvalsh(prop)[:,-1]<=1500**2)&(det>0)
        dist=np.full(len(s),np.inf)
        r=residual[info]
        dist[info]=np.einsum('ni,ni->n',r,np.linalg.solve(total[info],r[...,None])[:,:,0])
        good=dist<=16
        if good.any():
            found.append(np.column_stack((s[good],j[good],dist[good])))
    return np.concatenate(found) if found else np.empty((0,3))
