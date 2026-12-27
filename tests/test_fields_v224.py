import numpy as np
import pandas as pd
from deep_pm.fields_v224 import inject, moments, pseudo

def test_fixed_control_signal_and_signed_repeat():
    y=np.array([1.,-2.,3.,6.,5.])
    a=moments(y,np.arange(5))
    assert a['valid'] and a['point']==y.mean()
    n=10
    f=pd.DataFrame(dict(origin=np.repeat([0,1],5),ra_deg=np.arange(n),dec_deg=1.,pm_e=1.,pm_n=-3.,
        z_e=.2,z_n=-.03,r=20.,local=True,low_e=0.,low_n=0.))
    assert max(inject(f)['residual'])<1.e-12
    common=np.sin(np.arange(48))[None,:,None]*np.ones((n,1,2))
    a=pseudo(f,common)
    np.testing.assert_allclose(a['mean'][6:8],a['mean'][9:11]*5)
