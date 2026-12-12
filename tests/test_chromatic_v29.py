import pandas as pd
import numpy as np
from deep_pm.chromatic_model_v29 import design, features, names, regress, residualize
from deep_pm.chromatic_visits_v29 import role

def example():
    rng=np.random.default_rng(801)
    ids=np.repeat(np.arange(300),9)
    group=np.tile(np.arange(9),300)
    early=group<3
    colour=rng.normal(.55,.2,300)[ids]
    f=pd.DataFrame(dict(physical_id=ids,night=group,group=group,cell=ids%5,
                survey=np.where(early,'SDSS','NSC'),kind=np.where(early,'APO/r','DECam/g'),
                sec_z=1.2,ri=colour,gi=1.3*colour,r=rng.normal(21,1,300)[ids],
                ze=np.sin(group),zn=np.cos(group),dec_deg=5.,sigma_east_mas=10.,sigma_north_mas=12.))
    return features(f)

def test_gauge_and_signed_response():
    f=example()
    kinds=['APO/r','DECam/g']
    terms=names(kinds,'joint')
    assert terms[0]==('APO/r','dcr') and len(terms)==6
    beta=np.array([-7.,5.,3.,-2.,6.,-3.])
    y=design(f,terms)@beta
    f[['east','north']]=y+f.physical_id.to_numpy()[:,None]*.05+f.group.to_numpy()[:,None]*10.
    fit,_=regress(f,kinds,'joint')
    assert fit['rank']==len(terms)
    np.testing.assert_allclose(fit['coefficient'],beta,atol=1e-6)
    f['supported']=False
    assert np.all(design(f,terms)==0)

def test_demeaning_removes_only_static_part():
    f=example()
    x=np.column_stack([f.dc,f.dc*f.ze])
    out,_=residualize(x,np.ones(len(f)),[f.physical_id.to_numpy(),f.group.to_numpy()])
    assert np.std(out[:,1])>.05
    assert set(role(i) for i in range(100))=={'train','dev','final'}

def test_rigid_shifts_and_paired_sign():
    from deep_pm.chromatic_endpoints_v29 import delta
    a=np.array([[2.,3.],[1.,4.],[3.,2.]])
    np.testing.assert_allclose(delta(a,a,np.ones(len(a))),0)
    assert delta(a,a-.2,np.ones(len(a)))[0]<0

def test_ragged_weighted_projection():
    rng=np.random.default_rng(991)
    a=rng.integers(0,130,1000)
    b=rng.integers(0,220,1000)
    w=rng.uniform(.1,1,len(a))
    x=rng.normal(size=(len(a),7))
    u,err=residualize(x,w,[a,b])
    assert err<1.e-6
    for code in (a,b):
        for y in u.T:
            assert np.max(abs(np.bincount(code,y*w)))<3.e-5
