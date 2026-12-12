import numpy as np
from deep_pm.motion_corridor_v28 import candidates, position_covariance


def test_epoch_corridor_crosses_ra_seam_and_keeps_competition():
    # A one-arcsec/yr westward motion crosses the seam between epochs.
    obs=np.array([[359.9995,0,2020.0,50,50],[359.99951,0,2020.0,50,50],
                  [.0006,0,2020.0,50,50]])
    cov=np.diag([100,4,100,4])[None].astype(float)
    got=candidates(np.array([.0005]),np.zeros(1),np.array([2016.4]),
                   np.array([-1000.]),np.zeros(1),cov,obs,(0,0),np.zeros((3,2,2)))
    assert set(got[:,1])=={0,1}
    cov[0,0,1]=cov[0,1,0]=-2
    assert position_covariance(cov,np.array([2]))[0,0,0]==108
