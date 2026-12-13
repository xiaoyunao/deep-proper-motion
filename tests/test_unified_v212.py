import numpy as np
import pandas as pd
from deep_pm.unified_model_v212 import support,design
from deep_pm.unified_develop_v212 import cross,loo

def test_survey_support_is_separable():
    f=pd.DataFrame(dict(physical_id=list('abcde'),survey=['NSC']*4+['SDSS'],shape=['point','point','extended','point','point'],
         obs_gi=[1.,np.nan,1.,1.,1.],r=[np.nan,22.,22.,22.,22.],magnitude_error_median=.1,
         p22=.01,ze=[1.,1.,1.,np.nan,1.],zn=0.,sec_z=1.41,kind=['DECam/g']*4+['APO/r']))
    a=support(f)
    t=[('DECam/g',u,'point') for u in ('dcr','ce','mn')]+[('DECam/g','dcr','galaxy')]
    x=design(a,t)
    np.testing.assert_allclose(x[:,0,0],[.3,0,0,0,0])
    np.testing.assert_allclose(x[:,0,1],[.3,0,0,.3,0])
    np.testing.assert_allclose(x[:,1,2],[0,1,0,1,0])
    np.testing.assert_allclose(x[:,0,3],[0,0,.3,0,0])
    assert np.isfinite(x).all()

def test_nights_exclude_every_visit():
    f=pd.DataFrame({'physical_id':['a']*4,'night':[0,0,1,2]})
    v=np.array([[10.,11.,20.,30.]]).T
    np.testing.assert_allclose(cross(v,f).ravel(),[-15,-14,3,30-41/3])

def test_irregular_free_motion_held_prediction():
    t=np.array([2000.,2001.,2013.,2014.,2016.,2018.])
    v=np.column_stack([t,t**2/100.])
    c=np.repeat(np.array([[[800.,50.],[50.,500.]]]),len(t),axis=0)
    a=np.array([1.,-1.])+t[:,None]*np.array([.2,-.3])
    r,d,e,n=loo(v,t,c,a,t>2001.)
    np.testing.assert_allclose(d,0,atol=1e-9)
    np.testing.assert_allclose(e,0,atol=1e-9)
    np.testing.assert_allclose(n,0,atol=1e-9)

def test_new_fit_matches_original_state_and_draws():
    from deep_pm.unified_fit_v212 import fit
    from deep_pm.production_targets_v27 import fit_row
    rng=np.random.default_rng(88)
    x=rng.normal(size=(5,2))*23.
    t=np.array([2002.,2016.,2016.5,2017.,2019.])
    j=np.broadcast_to(np.eye(2),(5,2,2))
    c=j*3400.
    g=np.arange(5)
    group=np.array(list('abcde'))
    d=rng.normal(size=(5,48,2))
    survey=np.array(['SDSS']+['NSC']*4)
    center=(42.,23.)
    a=fit(x,t,c,j,g==0,group,center,d,d*0,np.zeros_like(j))
    b=fit_row(g,(survey,g*0,g,x,t,c,j*900,t,t,group),[(center,None,None,d,None,'mock')])
    np.testing.assert_allclose(a[:4],[b[k] for k in ['ra_deg','dec_deg','pm_e','pm_n']])
    np.testing.assert_allclose(a[4],b['cov4'],atol=1.e-9)
    extra=fit(x,t,c,j,g==0,group,center,d,-d,np.ones_like(j))
    np.testing.assert_allclose(extra[8]+extra[10]+extra[11],0.,atol=1.e-10)
    np.testing.assert_allclose(extra[9],0.,atol=1.e-10)
