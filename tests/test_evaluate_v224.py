import numpy as np
import pandas as pd
from deep_pm.evaluate_v224 import order_complement,paired,spatial,methods,diag

def test_quantile_by_actual_deletion():
    rng=np.random.default_rng(224)
    y=rng.normal(size=1234);g=rng.integers(0,35,len(y))
    for p in (.5,.68,.95):
        v=order_complement(y,g,p)
        np.testing.assert_allclose(v,[np.quantile(y[g!=i],p) for i in range(35)])

def test_paired_fields_and_covariance():
    gen=np.random.default_rng(224)
    n=800
    f=pd.DataFrame(dict(run=gen.integers(0,20,n),night=gen.integers(0,30,n),
       ra_deg=np.repeat(np.arange(20)*12.,40),dec_deg=15.,pm_e=gen.normal(size=n),
       pm_n=gen.normal(size=n),z_e=.25,z_n=-.2,low_e=.05,low_n=-.03,null_e=0.,null_n=0.,
       ve=25.,vn=36.,cen=-2.,zve=1.,zvn=4.,zcen=.3))
    m=methods(f)
    np.testing.assert_allclose(paired(m,f)['z']['point'][4:6],[-.25,.2])
    assert spatial(m,f)['cells']==20
    np.testing.assert_allclose(diag(f,m['z'],'z')['sigma'],np.sqrt([26,40]))
