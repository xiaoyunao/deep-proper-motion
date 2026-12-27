from types import SimpleNamespace
import pandas as pd
import pytest
from deep_pm.accept_members_v223 import ordered


def test_ordered_native():
    t=SimpleNamespace(physical_id='mock',fit_ids=['early','late'],groups=['run:2','n1'])
    f=pd.DataFrame(dict(detection_id=['late','early'],survey=['NSC','SDSS'],
                        exposure_id=['n1','run'],detector_id=['d','2'],
                        time_scale='TT',ra_deg=[0.01,359.98],dec_deg=2.,
                        observation_time=[58000.,53000.],sigma_east_mas=5.,sigma_north_mas=1000.))
    a=ordered(t,f)
    assert list(a.detection_id)==t.fit_ids and list(a.physical_group)==t.groups
    assert a.sigma_north_mas.iloc[0]==1000.
    for bad in [f.assign(time_scale='UTC'),f.assign(detector_id='0'),f.assign(sigma_east_mas=0),
                f.assign(sigma_north_mas=float('nan')),pd.concat([f,f])]:
        with pytest.raises(AssertionError):ordered(t,bad)
    with pytest.raises(KeyError):ordered(t,f.iloc[:1])
