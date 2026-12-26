import numpy as np
import pandas as pd
from deep_pm import stellar_fit_v217 as m


def test_all_prior_stages_excluded(tmp_path):
    hist=pd.DataFrame(dict(physical_id=[7],gid=['123'],group=['SDSS:run:3'],night=[1]))
    hist.to_parquet(tmp_path/'private_join.parquet',index=False)
    g=pd.DataFrame(dict(sid=[1,1,2,3],physical_id=[9,9,7,8],gid=['','123','',''],
                        group=['NSC:A','NSC:B','SDSS:run:1','SDSS:new:2'],night=[4,5,1,5]))
    assert m.unseen(g,[tmp_path]).tolist()==[False,False,False,True]
    assert g.newrun.tolist()==[True,True,False,True]
    assert g.newnight.tolist()==[True,True,False,True]


def test_reference_draw_cancellation(monkeypatch):
    # Synthetic non-diagonal Jacobian. A perfectly anticorrelated perturbation
    # cancels J draws, unlike quadrature addition or shuffled columns.
    old=m.old
    g=pd.DataFrame(dict(sid=[8]*3,sample='GPS1+',night=[1,2,3],sigma_east_mas=20.,
        sigma_north_mas=10.,kind=['APO/r','DECam/g','DECam/r'],r=21.,gi0=np.arange(3),
        dxe=0.,dxn=0.,other_e=2.,other_n=3.,jx=0.,jy=0.))
    for c in old.GP:g[c]=0.
    j=np.tile(np.array([[2.,1.],[0.,1.]]),(3,1,1))
    t=np.array([2005.5,2015.5,2020.5])
    shift=(t-2015.5)[:,None]*np.array([[1.,2.]])
    draws=np.random.default_rng(217).standard_normal((3,48,2))
    drawj=-draws@j.transpose(0,2,1)
    model=[(np.array([0.,0.]),None,np.zeros((3,2)),drawj)]
    c=np.tile(np.eye(2)*400.,(3,1,1))
    monkeypatch.setattr(old,'apply',lambda *args:(model[0][2],t,c,j,np.zeros_like(drawj),np.zeros_like(j)))
    monkeypatch.setattr(old,'setup_targets',lambda g:None)
    monkeypatch.setattr(old.prod,'CTX',(None,model,None,model),raising=False)
    monkeypatch.setattr(old,'MODEL',None,raising=False)
    row=m.transported(g,0,lambda *_:(shift,draws)).iloc[0]
    np.testing.assert_allclose([row.Te,row.Tn],[-6.,-5.],atol=1e-7)
    np.testing.assert_allclose(row.Tdraw,0.,atol=1e-10)
    assert row.Tchanged==2 and row.Tvisits==3
