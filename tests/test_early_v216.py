"""Pure in-memory checks: different endpoints, error components and identical epochs."""
from deep_pm import stellar_early_v216 as s
from deep_pm import stellar_readout_v216 as r
import numpy as np
import pandas as pd

def test_arms(monkeypatch):
    n=4
    j=np.tile(np.eye(2),(n,1,1))
    t=np.array([2001.,2009.,2015.,2018.])
    xy=np.zeros((n,2))
    names=['SDSS:1:1','SDSS:2:1','NSC:1','NSC:2']
    draw=np.zeros((n,48,2))
    monkeypatch.setattr(s,'apply',lambda *args:(xy,t,2600*j,j,draw,j*0))
    monkeypatch.setattr(s.prod,'CTX',(None,[((10.,10.),None,xy,draw)],{},[(None,None,xy)]),raising=False)
    monkeypatch.setattr(s,'GR',pd.DataFrame(dict(Lx=[10.,10.,-5.,-5.],Ly=[0.]*n,Ldraw=list(draw.reshape(n,-1)),
         conn=0,Llast=.03),index=names),raising=False)
    for key,x in [('RA0',9.),('RA1',11.),('DEC0',9.),('DEC1',11.)]:
        monkeypatch.setattr(s,key,{'test':x},raising=False)
    for key,x in [('DEV',True),('MODES','JL'),('MODEL',None)]:
        monkeypatch.setattr(s,key,x,raising=False)
    f=pd.DataFrame(dict(physical_id='x',sid=1,sample='QSO',origin='test',mode='joint_multi_epoch',zone=3,
          r=21.,je=0.,jn=0.,strict=True,triplet=False,pointlike=True,other_e=0.,other_n=0.,error_e=0.,error_n=0.,
          jsee=3.,jsen=3.,obs_gi=.9,ra_deg=10.,dec_deg=10.,component=0,group=names,night=np.arange(n),jx=0.,jy=0.,
          dxe=0.,dxn=0.,gi0=np.arange(n),newnight=True,newgroup=True,newrun=True,sigma_east_mas=10.,
          sigma_north_mas=10.,kind=['APO/r']*2+['DECam/g']*2,sec_z=1.3,ze=1.,zn=0.,observation_time=t*365.25))
    for col in s.GP:f[col]=0.
    out=s.evalpart(f,0)
    assert len(out)==1 and out.Le.iat[0]>0.
    a=r.mechanism(out,True)
    assert a['gauge']['total']['p'][0]<1.e-6
    assert a['gauge']['early']['p'][0]>.1
    assert a['combined_error']['p'][1]<1.e-5
    assert np.isfinite(out.Lcov.iat[0]).all()
