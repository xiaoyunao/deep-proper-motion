"""No science inputs. Check signs, metric, posterior separation and split propagation."""
import numpy as np
from deep_pm.motion_v226 import fit4,held,factor
from deep_pm.metrics_v226 import quant,stat,bootquant
from deep_pm.coordinate_metric import fit_vector_motion

def test_pair():
    t=np.array([2002.,2017.])
    y=np.array([[0.,50.],[150.,20.]])
    c=np.tile(np.eye(2),(2,1,1))
    a,b=[fit_vector_motion(y,t,v,2015.5) for v in [c,c*np.array([1.e6,1.])[:,None,None]]]
    np.testing.assert_allclose(a.coeff,b.coeff,atol=.0001)
def test_shared():
    rng=np.random.default_rng(226)
    t=np.arange(2000.,2019.)
    y=np.column_stack([90+(t-2015.5)*3,14-(t-2015.5)*2])
    j=np.tile(np.eye(2),(len(t),1,1))
    d=rng.normal(size=(1,48,2))*15
    n=np.repeat(d,len(t),axis=0)
    e=t<2005
    args=y,t,j*3000,j,n,j
    z,V,L,R,Q,H,m=fit4(*args,e,(0.,0.))
    assert np.allclose(z[2:],[3,-2]) and np.linalg.eigvalsh(V).min()>0
    assert np.allclose(V,L.sum(0))
    assert np.max(abs(R[:,[1,3]]))<1.e-5
    np.testing.assert_allclose(R[:,0],-(d[0,:,0]-d[0,:,0].mean()),atol=1.e-5)
    r,v=held(*args,e)
    assert abs(r).max()<1.e-6 and np.all(v[:,0,0]>0.)
    assert np.allclose(v,held(y,t,j*3000,j,n*0,j*0,e)[1])
    a,b=factor(H,n,j)
    assert np.max(abs(factor(H,n+2*n,j)[0]-3*a))<1e-9
def test_weighted():
    x=np.array([2,7,1]);w=np.array([1,2,1])
    assert quant(x,w)==2
    assert bootquant(x,np.arange(3),w[None,:])[0]==2
    a=np.array([[1.,3.],[6.,2.],[0.,2.]])
    assert stat(a)['centered']==stat(a-[3.,5.])['centered']

from deep_pm.catalogue_v226 import skybox,mean_covariance
import pandas as pd
def test_scoped():
    a=pd.DataFrame({'ra':[0.,3.,359.9,10.],'dec':[0.]*4})
    assert list(skybox(a,[359,3,-1,1]))==[True,False,True,False]
    draws=np.arange(48.)-23.5
    v=np.tile(draws[:,None],(1,4))
    p=np.zeros((5,4,4));p[0]=np.eye(4)
    q=pd.DataFrame(dict(physical_id=[1,2],parts=[p.ravel()]*2,response=[v.ravel()]*2))
    for w in ([.5,.5],[1,-1]):
        c,d=mean_covariance(q,w)
        assert np.allclose(c,np.eye(2)*np.sum(np.square(w)))
        assert np.allclose(d,np.var(draws,ddof=1)*sum(w)**2)
