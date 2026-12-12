from types import SimpleNamespace
import numpy as np
from deep_pm.motion_adoption_v28 import conflict_selection
from deep_pm.motion_refit_v28 import held_innovation


def test_duplicate_proposals_and_competing_native_detection():
    a={"physical_id":"first","ids":["1","2"]}
    b={"physical_id":"second","ids":["2","3"]}
    c={"physical_id":"third","ids":["4"]}
    unique,ambiguous=conflict_selection([a,a,b,c])
    assert len(unique)==3 and ambiguous=={"first","second"}


def test_common_reference_shift_cancels_in_year_prediction():
    influence=np.zeros((4,2,2))
    influence[0,:,0]=.5
    influence[2,:,1]=.5
    model=SimpleNamespace(influence=influence,epoch=2015.,cov=np.eye(4),
        predict=lambda years:np.zeros((len(years),2)))
    xy=np.array([[0.,0.],[0.,0.],[1.,2.]])
    t=np.array([2014.,2016.,2015.])
    cov=np.tile(np.eye(2),(3,1,1))
    draws=np.tile(np.random.default_rng(30).normal(size=(1,48,2)),(3,1,1))
    args=(model,np.array([0,1]),np.array([2]),xy,t,cov,np.arange(3))
    np.testing.assert_allclose(held_innovation(*args,draws),held_innovation(*args,draws*0))



def test_rejected_visit_in_a_different_reference_component():
    import pandas as pd
    from deep_pm.motion_refit_v28 import assess

    names=[str(i) for i in range(5)]
    visits=pd.DataFrame(dict(seed="probe",route="gaia_seed",trial="actual",origin="test",
        survey="NSC",band="r",exposure_id=names,detector_id="1",detection_id=names,
        previous_id=None,previous_members=None,chi2_pred=0.,sigma_east_mas=40.,sigma_north_mas=40.,
        magnitude=21.,magnitude_error=.1,ra_deg=32.,dec_deg=-1.,observation_time=np.arange(5)*365.+53000.,
        quality_flags=[0,0,0,0,4]))
    reference={x:(0,0) for x in names[:-1]}
    reference[names[-1]]=(1,164408)
    context=(reference,[([32.,-1.],None,np.zeros((1,2)))])
    result,state=assess(None,visits,pd.DataFrame(),context,"policy","fixture")
    assert result["outcome"]=="independent_time_support" and state is None
