import numpy as np
import pandas as pd
from deep_pm.final_model_v211 import core_response,colour
from deep_pm.final_pairs_v211 import hist

def test_gauge_and_draws_are_matched():
    rng=np.random.default_rng(41)
    nsc=np.arange(11)>2
    zero=rng.normal(size=(11,2))
    zero-=np.median(zero[nsc],axis=0)
    basis=rng.normal(size=(11,2,3))
    theta=rng.normal(size=3)
    dev=rng.normal(size=(48,3))
    delta,draws=core_response(zero,basis,nsc,theta,dev)
    for j in range(48):
        actual=zero-basis@(theta+dev[j])
        actual-=np.median(actual[nsc],axis=0)
        np.testing.assert_allclose(zero+delta+draws[:,j],actual,atol=1e-12)

def test_histogram_retains_tails_and_rebins_visits():
    f=pd.DataFrame({'x':[.1]*40+[1.1]*80,'y':[1.]*40+[4.]*80})
    d=hist(f,'x','y',np.arange(3),np.arange(3))
    assert d['n']==120 and np.sum(d['density'])==40
    assert d['trend']==[[1.,4.,0.,120]]

def test_colour_missing_and_shared():
    f=pd.DataFrame(dict(physical_id=[1,1,2],obs_ri=.4,obs_gi=.9,r=21.,
       var_gi=[.04,np.nan,np.nan],var_ri=[.02,np.nan,np.nan],cov_ri_gi=[.01,np.nan,np.nan],
       survey=['SDSS','NSC','NSC'],magnitude=20.,magnitude_error=.1,kind='x',supported=True))
    a=colour(f)
    assert a.supported.tolist()==[True,True,False]
    np.testing.assert_allclose(a.dc,[.1,.2,.2])

def test_pairs_use_actual_surveys_and_independent_denominators():
    from deep_pm.final_pairs_v211 import subsets
    f=pd.DataFrame(dict(status='finite',zone=[3,3,1,3],early=[True,False,True,True],late=True,
        mode=['joint_multi_epoch','nsc_only','joint_two_epoch','joint_multi_epoch'],
        nsc_pm_e=[None,1.,1.,1.],nsc_pm_n=0.,xiao_pm_e=[0.,1.,1.,None],xiao_pm_n=0.))
    a=subsets(f)
    assert list(a['xiao'].index)==[0]
    assert list(a['nsc'].index)==[1,2,3]
