"""Ground fit only. H and signed reference response use the same final IRLS weights."""
import numpy as np
from .coordinate_metric import fit_vector_motion,design_matrix
from .standard_motion import icrs_motion

def sandwich(h,c):
    return np.einsum('pni,nij,qnj->pq',h,c,h)
def factor(h,n,p):
    a=-np.einsum('pni,ndi->dp',h,n)
    b=-np.einsum('pni,nij->pj',h,p)
    return a-a.mean(axis=0),b
def fit4(y,t,c,j,n,p,early,center,floors=None):
    m=fit_vector_motion(y,t,c,2015.5)
    u=icrs_motion(*m.coeff,center)
    h=np.einsum('ij,jna->ina',u['state_jacobian'],m.influence)
    a,b=factor(h,n,p)
    floor=(2500. if floors is None else floors[:,None,None]**2)*(j@j.transpose(0,2,1))
    w=m.weight[:,None,None]
    raw=(c-floor)/w
    parts=np.array([sandwich(h[:,early],raw[early]),sandwich(h[:,~early],raw[~early]),
        sandwich(h,floor/w),a.T@a/47.,b@b.T])
    cov=parts.sum(axis=0)
    cov=(cov+cov.T)/2
    np.linalg.cholesky(cov)
    state=np.array([*u['position_deg'],*u['pm_icrs_masyr']])
    return state,cov,parts,a,b,h,m

def held(y,t,c,j,n,p,mask,alt=None):
    keep=~mask
    m=fit_vector_motion(y[keep],t[keep],c[keep],2015.5)
    x=design_matrix(t[mask],2015.5)
    pred=np.einsum('nip,p->ni',x,np.asarray(m.coeff).T.reshape(4))
    r=y[mask]-pred
    h=-np.einsum('nip,pka->nika',x,m.influence)
    u,d=factor(m.influence,n[keep],p[keep])
    a=-n[mask]-np.einsum('nip,dp->ndi',x,u)
    a-=a.mean(axis=1,keepdims=True)
    b=-p[mask]-x@d
    shared=a.transpose(0,2,1)@a/47+b@b.transpose(0,2,1)
    known=np.einsum('qink,nkj,qlnj->qil',h,c[keep]/m.weight[:,None,None],h)+shared
    if alt is not None:
        alt=np.einsum('qink,nkj,qlnj->qil',h,alt[keep]/m.weight[:,None,None],h)+shared+alt[mask]
    inv=np.linalg.inv(j[mask])
    if alt is not None:
        return (inv@r[...,None])[...,0],inv@known@inv.transpose(0,2,1),inv@alt@inv.transpose(0,2,1)
    return (inv@r[...,None])[...,0],inv@known@inv.transpose(0,2,1)
