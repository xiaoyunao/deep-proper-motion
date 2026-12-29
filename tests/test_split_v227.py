"""Only generated inputs. Point values are irrelevant to the corrected propagation."""
import numpy as np
import pandas as pd
import pytest
from deep_pm.split_v227 import difference_cov,direct_cov,report,_select
from deep_pm.motion_v226 import sandwich

def test_difference():
    rng = np.random.default_rng(227)
    n = rng.normal(size=(13,48,2))
    p = rng.normal(size=(13,2,2))
    x = rng.normal(size=(13,2,2))
    c = x@x.transpose(0,2,1) + np.eye(2)
    def fit(start,end):
        h = np.zeros((2,13,2)); w = np.zeros(13)
        h[:,start:end] = rng.normal(size=(2,end-start,2))
        w[start:end] = rng.uniform(.1,1,end-start)
        return None,h,w
    a,b,t = fit(0,5),fit(5,13),fit(2,13)
    np.testing.assert_array_equal(difference_cov(a,a,c,n,p),np.zeros((2,2)))
    q = sandwich(a[1][:,:5],c[:5]/a[2][:5,None,None])+sandwich(b[1][:,5:],c[5:]/b[2][5:,None,None])
    np.testing.assert_allclose(q,difference_cov(a,b,c,0*n,0*p))
    for u in (a,b,t):
        np.testing.assert_allclose(difference_cov(a,u,c,n,p),direct_cov(a,u,c,n,p),atol=1e-12)
    bad = a[2].copy()
    bad[0]=0.
    with pytest.raises(ValueError):
        difference_cov((None,a[1],bad),b,c,n,p)

def test_report():
    q = pd.DataFrame(dict(physical_id=np.arange(100),stage='stars',sdss_runs=2,pointlike=True,half=22.5,
                         status='processed',key_id=1,nfit=4,ra_deg=0.,obs_gi=.5,component=0))
    _, s, c = _select(q)
    assert c[0][-2:]==[100,64] and len(s)==64
    z = s[['physical_id']].assign(method='both',de=1,dn=1,ve=1,vn=1,en=0,ae=.5,an=.5,aen=0)
    m = report(s.assign(runs=2),z,pd.DataFrame(),s)['star/22.5/many/both']['source']
    assert m['changed']==64 and m['W0']['ellipse']==[1.,1.] and m['repeat']['ellipse']==[0.,1.]
