import numpy as np
import pandas as pd
from deep_pm.stellar_network_v215 import peel,design,kernels

def test_peel_and_reweight():
    sid=np.repeat(np.arange(8),3)
    i=np.tile(np.arange(3),8)
    f=pd.DataFrame(dict(sid=sid,group=i,cx=12+i,cy=i*.5,dxe=0.,dxn=0.,
        sample='ref',kind='a',prole='galaxy',a0=1.,a1=0.,a2=0.,a3=1.,
        sigma_east_mas=7.,sigma_north_mas=8.))
    h=f.copy()
    h.loc[h.sid>=5,'group']=4
    assert set(peel(h).sid)==set(range(5))
    assert peel(h[h.sid!=0]).empty
    a,r,meta=kernels.solve(f,list(range(3)),i,'G',{},fixed_updates=6)
    assert meta['iterations']==7
    np.testing.assert_allclose(a-a[0],np.outer(np.arange(3),[1,.5]),atol=1e-8)
    assert np.max(abs(r))<1e-8

def test_reference_geometry():
    v=np.zeros(4)
    x=design(v,v,np.array([1.7,np.nan,.7,1.7]),np.array([[.8,.6,0]]*3+[[0.,1.,0.]]),(0.,0.))
    np.testing.assert_allclose(x,[[.75,0],[0,0],[0,0],[0,0]],atol=1e-9)
