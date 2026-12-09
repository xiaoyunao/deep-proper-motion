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


def test_floating_colour_gauge_and_synchronized_reference_draws():
    rng=np.random.default_rng(88)
    refs,g=np.indices((22,4)).reshape(2,-1)
    z=np.array([[.6,.1],[.2,-.5],[.9,.4],[-.5,-.7]])[g]
    colour=rng.normal(0.,.6,22)[refs]
    feat=z*colour[:,None]
    xy=rng.normal(0.,40.,(22,2))[refs]+rng.normal(0.,8.,(4,2))[g]+feat*9.
    obs=pd.DataFrame(dict(reference=refs,group=g,kind="k",survey="NSC"))
    shifts=rng.normal(0.,1.,(4,4,2))
    sample=dict(ref=refs,weights=np.ones((4,22)),colour=np.zeros((4,22,2)),known=np.ones(22,bool),
                original_active=np.ones(22,bool),early=np.zeros(len(g),bool),index=g,original=shifts,
                zenith=z,replicates=4)
    cc=np.broadcast_to(np.eye(2)*50**2,(len(g),2,2))
    _,_,point,b,draws,info=fit(obs,xy,cc,feat,["k"],sample)
    np.testing.assert_allclose(b,[9.],atol=1e-3)
    np.testing.assert_allclose(np.median(point,axis=0),0.,atol=1e-6)
    assert info["floating_subgraphs"]==1
    total=shifts.transpose(1,0,2)+draws[1]
    np.testing.assert_allclose(total-total[:,[0],:],0.,atol=.001)
    np.testing.assert_allclose(draws[2],0.,atol=.001)


def test_sparse_signed_manifest_does_not_require_optional_photometry(tmp_path):
    import json
    import pandas as pd
    from deep_pm.io import digest
    from deep_pm.reference_visits_v26 import published_ri
    source = tmp_path
    manifest = source / "run_manifest.json"
    manifest.write_text(json.dumps({"stages":{"input":[{"state":"completed","outputs":{}}]}}))
    out, origin = published_ri(source, pd.Series(["SDSS:1"]), None)
    assert out.empty and origin == "colour_unavailable"
    phot = source / "sdss.csv"
    phot.write_text("objid,psfmag_r,psfmag_i\n1,20.1,19.8\n")
    manifest.write_text(json.dumps({"stages":{"input":[{"state":"completed","outputs":{"sdss.csv":digest(phot)}}]}}))
    out, origin = published_ri(source, ["SDSS:1"], None)
    assert abs(out["SDSS:1"]-.3)<1e-10
    assert origin == "signed_sdss_photometry"
    phot.write_text("objid,psfmag_r,psfmag_i\n1,20.1,19.1\n")
    import pytest
    with pytest.raises(ValueError, match="Changed registered input"):
        published_ri(source, ["SDSS:1"], None)


def test_registered_track_tuple_indexes_detections_along_one_axis():
    from deep_pm.motion_ordinary_v26 import truth_recovered
    survey=np.array(["SDSS","NSC","NSC","NSC"])
    labels=np.array([1,1,2,1])
    assert truth_recovered([(0,1,3)],survey,labels,1,3)
    assert not truth_recovered([(0,2,3),(1,3)],survey,labels,1,3)
