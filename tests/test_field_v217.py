"""Numerical invariants independent of the survey results."""
import numpy as np
import pandas as pd
from deep_pm.stellar_field_v217 import sky_basis, rotation, kernel, surface, subtract_mean, shared


def test_native_en_wrap_transport():
    a=sky_basis([359.93,.02],[65,-42])
    b=sky_basis([.01,359.98],[65.1,-42.1])
    c,s=rotation(a,b)
    e,n=rotation(b,a)
    np.testing.assert_allclose(c,e)
    np.testing.assert_allclose(s,-n)
    np.testing.assert_allclose(c*c+s*s,1)
    assert s[0]<0


def test_synchronous_jump():
    triad=sky_basis([1.,.85,1.4],[0.]*3)
    w=np.array([1.,1.,90.])/900.
    r=np.array([[10.,-2.],[5.,3.],[500.,200.]])
    m=np.tile(np.array([.5,1.5]),(3,1))
    h=m[:,:,None]*r[:,None]
    out,strength=kernel(triad[:1],triad,w,r,h,m)
    p=1+.75**2
    np.testing.assert_allclose(strength,p/900.)
    z=r[0]+r[1]*.75**2
    np.testing.assert_allclose(out[0,0],z/(1+p))
    val=m[0,:,None]*z/(1+p*m[0,:,None])
    np.testing.assert_allclose(out[0,1:],val-val.mean(0))


def test_constant_sky_modes_cancel():
    w=np.array([[[2.,.9],[.9,3.]],np.eye(2)]*2)
    g=np.repeat([0,1],2)
    v=np.arange(2*2*49,dtype=float).reshape(2,2,49)[g]
    np.testing.assert_allclose(subtract_mean(w,[0,2],v,g),0,atol=1e-12)
    a=shared((2,3))
    assert a.shape==(2,3) and not a.any()


def test_edge_continuity_and_unsupported():
    v=pd.DataFrame(dict(ra_deg=[359.999999999,1e-9,0.,0.],dec_deg=[0.]*4,group=['a','a','b','c']))
    r=pd.DataFrame(dict(ra_deg=[359.99,1.],dec_deg=[.01,0.],group=['a','b'],q=[.001,.001],e=[1.,5.],n=[10.,9.]))
    d=surface(r,v)
    np.testing.assert_allclose(d[0],d[1],atol=1e-7)
    assert d[0,1]>3. and (d[2:]==0).all()
    np.testing.assert_allclose(d,surface(r.iloc[:1],v),atol=1.e-10)


def test_reference_perturbations_are_centered_before_mask(monkeypatch):
    import deep_pm.stellar_field_v217 as f
    center=(0.,0.)
    point=np.array([[4.,7.],[0.,0.],[10.,10.]])
    perturb=np.broadcast_to(np.arange(48)[None,:,None],(3,48,2)).astype(float).copy()
    perturb[1]*=2
    t=pd.DataFrame(dict(ra=[.0],dec=[.0],gi=[np.nan],rid=[0]))
    meta=dict(PHOT=t,PTR=np.array([0,3]),GROUPS=np.arange(3),MODEL=(center,None,point,perturb),
              PREC=np.tile(np.array([1.,0.,1.]),(3,1)),ROBUST=np.ones(3),
              VALUES=point+np.array([[1.,1.],[5.,2.],[3.,6.]]),USE=np.array([True,False,True]),
              ZEN=np.zeros((3,3)),COEF=np.zeros((3,48)),ETA=np.ones((1,48)),
              START=np.array([0,2]),DATA=np.zeros((2,5)),DRAW=np.zeros((2,48,2)))
    for k,v in meta.items():monkeypatch.setattr(f,k,v,raising=False)
    assert f.references((0,1))==2
    np.testing.assert_allclose(f.DATA[:,3:],[[-2.,-2.],[0.,3.]])
    np.testing.assert_allclose(f.DRAW[:,-1],f.DATA[:,3:]+47/3)


def test_matching_is_mutual_and_controls_physical_groups():
    from deep_pm.stellar_check_v217 import match
    q=pd.DataFrame(dict(first=['a','a'],last=['b','b'],origin=['z','z'],early=['a','a'],
                        late=['n','n'],ra=[359.99,.05],dec=[.0,.0]))
    for m in 'JLT':
        q[m+'e']=[0.,10.]
        q[m+'n']=[0.,-10.]
    g=q.iloc[:1].assign(ra=.01)
    assert match(q,g.assign(first='c'))['n']==0
    x=match(q,g)
    assert x['n']==1
    np.testing.assert_allclose(x['diff'],0.)
