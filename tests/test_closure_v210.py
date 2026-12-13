import numpy as np
from deep_pm.closure_schur_v210 import response,regauge,shifts
from deep_pm.full_reference_solver import SchurProblem
from deep_pm.coordinate_metric import sky_basis,forward_jacobian
from deep_pm.closure_scope_v210 import locate,index_bounds

def test_frozen_response_and_gauge():
    rng=np.random.default_rng(9)
    ptr=np.arange(0,61,3)
    g=np.array([rng.choice(6,3,replace=False) for _ in range(20)]).ravel().astype('i4')
    p=np.tile([.4,.1,.3],(60,1))
    w=rng.uniform(.2,1,len(g))
    y=rng.normal(size=(len(g),2))
    delta=rng.normal(size=y.shape)
    band=np.array([0,1,0,1,-1,-1])
    delta[band[g]<0]=0
    (x,err),diff=response(ptr,g,p,w,delta,band,2)
    def fit(a):
        return SchurProblem(ptr,g,p,a,w,len(band)).solve()[0]
    c=np.array([-3.,1.6])
    expected=fit(y-delta*c[band[g],None])
    np.testing.assert_allclose(regauge(fit(y),x@c,band>=0),regauge(expected,0,band>=0),atol=1.e-7)
    assert diff<1.e-9 and max(err)<1.e-7

def test_geometry_signs_and_wrap():
    ra,dec=np.array([0.]),np.array([0.])
    z=np.array([[1.,1.,0.],[1.,0.,1.]])/np.sqrt(2.)
    a=shifts(np.array([0,2]),np.array([0,1]),sky_basis(ra,dec),forward_jacobian(ra,dec,(0.,0.)),z,np.array([1.7]))
    np.testing.assert_allclose(a,np.eye(2))
    ptr,idx=index_bounds(np.array([[-1,0,89,90]]),1)
    norms=np.array([[[1.,0.,0.]]*4])
    positions=locate(np.array([359.9,.1,15.]),np.zeros(3),ptr,idx,norms,np.zeros((1,4)),
        np.array([[359.,361.,-1.,1.]]),ptr,idx,1)
    assert list(positions)==[3,3,0]
