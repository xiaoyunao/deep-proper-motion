import numpy as np
import pandas as pd

from deep_pm.color_design_v26 import fit
from deep_pm.motion_rescue_v26 import generate


def test_color_slope_separate_from_fixed_group_offsets():
    rng=np.random.default_rng(26)
    src,group=np.indices((45,5)).reshape(2,-1)
    band=np.array(["A","A","B","B","A"])[group]
    observed=rng.uniform(-.5,2,45)[src]
    zen=np.array([[.1,.8],[-.5,.2],[.7,-.1],[-.1,-.8],[.55,.2]])[group]
    feat=observed[:,None]*zen
    xy=rng.normal(0,100,(45,2))[src]+rng.normal(0,6,(5,2))[group]+np.where(band=="A",19.,-11.)[:,None]*feat
    frame=pd.DataFrame(dict(reference=src,group=group,kind=band))
    cov=np.broadcast_to(np.array([[100.,7.],[7.,200.]]),(len(src),2,2))
    _,_,_,beta=fit(frame,xy,cov,feat,["A","B"])
    np.testing.assert_allclose(beta,[19,-11],atol=.001)


def test_moving_source_recovered_through_a_third_time_group():
    t=np.array([2002.,2014.,2015.,2016.])
    xy=np.array([250.,-195.])*(t[:,None]-2015.5)
    cov=np.broadcast_to(np.eye(2)*80**2,(4,2,2))
    survey=np.array(["SDSS","NSC","NSC","NSC"])
    tracks,quality=generate(xy,t,cov,survey,np.array(["s","n1","n2","n3"]))
    assert not quality["seed_limit"]
    assert any(set(track)==set(range(4)) for track in tracks)
    tracks,_=generate(xy[:2],t[:2],cov[:2],survey[:2],np.array(["s","n1"]))
    assert tracks==[]


def test_shared_target_colour_does_not_average_down_across_exposures():
    from deep_pm.sdss_colour_cov_v26 import photometry_response
    measurements=pd.DataFrame([[.3,.75,.016,.025,.009]], index=["SDSS:1"],
                              columns=["ri","gi","var_ri","var_gi","cov_ri_gi"])
    obs=pd.DataFrame({"survey":["SDSS","NSC","NSC"],"detection_id":["SDSS:1","a","b"]})
    # Equal and opposite contributions of the same uncertain g-i must cancel.
    influence=np.zeros((4,3,2))
    influence[1,:,0]=[0.,1.,-1.]
    delta=photometry_response(obs,np.ones((3,2)),np.ones(3),np.ones(3,bool),influence,
                              np.random.default_rng(1),measurements)
    np.testing.assert_array_equal(delta,np.zeros((48,4)))
