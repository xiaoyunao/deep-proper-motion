"""Direct matrix and group-isolation checks without a catalogue."""
import numpy as np
from deep_pm.stellar_fit_v218 import predict,blocks


def test_covariance_increment_equals_full_visit_covariance():
    rng=np.random.default_rng(128)
    n=8
    op=rng.normal(size=(2,n,2))
    j=rng.normal(size=(n,2,2))
    sd=np.arange(n)<2
    night=np.array(list('abcccdee'))
    w=np.linspace(.3,1,n)
    g=blocks(op,j,w,sd,night)
    mask=(night[:,None]==night[None,:])&~sd[:,None]&~np.eye(n,dtype=bool)
    cov=np.diag(np.where(sd,900,400)/w)+81*mask
    full=np.einsum('pni,nij->pnj',op,j).reshape(2,-1)
    response=900*g['Gsd']+400*g['Gns']+81*g['Goff']
    np.testing.assert_allclose(response.reshape(2,2),full@np.kron(cov,np.eye(2))@full.T)


def test_held_night_disjoint_and_subtracted_once():
    time=np.array([1999.,2001.,2014.,2014.001,2019.])
    early=np.arange(5)<2
    nights=np.array(list('abccd'))
    obs=np.column_stack((time,-time))
    args=(np.repeat(np.eye(2)[None],5,axis=0),)*2
    def hold(v):
        return predict(time,v,*args,np.zeros((5,48,2)),np.zeros((5,2,2)),early,nights,nights,0,False)
    base=hold(obs)
    assert base['test_group']=='c' and base['dropped']==2
    obs[3]+=2000.
    np.testing.assert_allclose(hold(obs)['W'],base['W'])
    np.testing.assert_allclose(hold(obs)['Te'],0,atol=1e-9)
    obs[2,0]+=73.
    np.testing.assert_allclose(hold(obs)['Te'],73.)
    assert predict(time,obs,*args,np.zeros((5,48,2)),np.zeros((5,2,2)),early,nights,
                   np.array(['a']*5),0,True) is None

def test_replay_historical_external_and_gaia(monkeypatch):
    import pandas as pd
    from deep_pm import stellar_fit_v218 as m
    old=m.old
    t=np.array([2004.,2006.,2017.,2017.001,2019.])
    n=len(t)
    g=pd.DataFrame(dict(sid=[11]*n,sample='HLC',origin='abc',mode='joint_multi_epoch',
        zone=3,error_e=1.,error_n=2.,r=22.1,pointlike=True,refmag=22.3,component=0,
        physical_id='star',gi0=np.arange(n),night=list('abccd'),kind=['APO/r']*2+['DECam/g']*3,
        group=['SDSS:1:5','SDSS:2:1','A','B','C'],dxe=0.,dxn=0.,obs_gi=.6,observation_time=t,
        sigma_east_mas=20.,sigma_north_mas=17.,ra_deg=34.,dec_deg=2.,je=0.,jn=0.,
        other_e=1.,other_n=2.,jx=0.,jy=0.))
    for c in old.GP:g[c]=0.
    j=np.tile(np.eye(2),(n,1,1))
    shift=(t-2015.5)[:,None]*np.array([[1.,2.]])
    draws=np.random.default_rng(218).standard_normal((n,48,2))
    model=[(np.array([0.,0.]),None,np.zeros((n,2)),draws)]
    c=np.tile(np.eye(2)*2800.,(n,1,1))
    monkeypatch.setattr(old,'apply',lambda *args:(model[0][2],t,c,j,np.zeros_like(draws),np.zeros_like(j)))
    monkeypatch.setattr(old,'setup_targets',lambda g:None)
    monkeypatch.setattr(old.prod,'CTX',(None,model,None,model),raising=False)
    monkeypatch.setattr(m.grid,'lookup',lambda *_:(shift,-draws))
    monkeypatch.setattr(m,'CONTROL',None,raising=False)
    a,z=m.evaluate(g,0)
    assert z.empty and len(a)==3
    np.testing.assert_allclose(a.loc[0,['Te','Tn']].to_numpy(float),[-2.,-4.],atol=1.e-7)
    ctl=a.iloc[:1].set_index('sid').rename(columns={'W':'Tcov'})
    monkeypatch.setattr(m,'CONTROL',ctl)
    res,_=m.evaluate(g,0)
    assert res.dpm.max()==res.dcov.max()==0
    monkeypatch.setattr(m,'CONTROL',None)
    _,z=m.evaluate(g.assign(sample='test'),0)
    assert len(z)==5 and np.stack(z.gradient).shape==(n,14)
    np.testing.assert_allclose(np.stack(z.common),0.)
