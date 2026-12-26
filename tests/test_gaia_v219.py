import numpy as np
import pandas as pd
from scipy import sparse

from deep_pm import stellar_gaia_v219 as gaia
from deep_pm.coordinate_metric import sky_basis


def test_held_sky_time_and_crossing():
    f=pd.DataFrame(dict(sid=np.arange(20),ra_deg=np.arange(20)/20,dec_deg=20.,
                        kind='DECam/r',group='foo',night='n'))
    t,a=gaia.split(f,set(),set())
    assert t.any() and a.any() and not (t&a).any()
    i,j=np.flatnonzero(t)[0],np.flatnonzero(a)[0]
    f.loc[j,'sid']=f.sid[i]
    t,a=gaia.split(f,set(),set())
    assert t[i] and not a[j]
    assert not any(x.any() for x in gaia.split(f,{'foo'},set()))
    assert not any(x.any() for x in gaia.split(f,set(),{'n'}))


def test_kernel_and_native_en():
    rng=np.random.default_rng(56)
    ref=sky_basis(rng.uniform(-.15,.15,100),rng.uniform(-.15,.15,100))
    q=rng.uniform(.1,2,100)
    anchors=ref[:6]
    U,n,bound,_=gaia.kernel(ref,q,anchors,np.ones(6),ref)
    assert n>=40 and bound<1.e-11
    z=rng.normal(size=(6,2))
    O=gaia._real_mat(sparse.csr_matrix(U))
    real=(O@z.ravel()).reshape(-1,2)
    np.testing.assert_allclose(np.dot(q,real),np.zeros(2),atol=1.e-10)
    np.testing.assert_allclose(real[:,1],(U@(z[:,0]+1j*z[:,1])).imag,atol=1.e-12)
    assert gaia.kernel(ref,q,anchors[:3],np.ones(3),ref) is None


def test_repeated_anchor_and_shared_ref():
    m=sparse.csr_matrix([[1,0,0,0,0,0],[0,1,0,0,0,0]])
    b=sparse.csr_matrix([[0,0,.5,0,.5,0],[0,0,0,.5,0,.5]])
    factors=gaia._source_gradient(np.ones((3,2,7)),np.array([0,1,1]))
    draws=np.tile(np.arange(48),(6,1))
    z=gaia.variance(m,b,np.ones((3,2)),factors,draws,np.ones(3))
    np.testing.assert_allclose(z[0],[[1.5,1.5],[14.,14.],[0.,0.]],atol=1.e-12)


def test_joint_test(monkeypatch):
    from deep_pm import stellar_fit_v218 as replay
    rng=np.random.default_rng(15)
    n=120
    p=np.repeat(np.arange(n),5)
    times=np.tile([52000.,53000.,57100.,57300.,59000.],n)
    t=gaia.old.prod
    monkeypatch.setattr(t,'CTX',(None,[((1.,20.),)]),raising=False)
    ra=np.repeat(rng.uniform(.80,1.2,n),5)
    dec=np.repeat(rng.uniform(19.8,20.2,n),5)
    g=pd.DataFrame(dict(sid=p,sec_z=1.,ze=0.,zn=0.,sample='test',origin=p%7,mode='joint_multi_epoch',
        zone=3,error_e=1.,error_n=2.,r=20.1,pointlike=True,refmag=22.3,component=0,
        physical_id=p.astype(str),gid=p.astype(str),gi0=np.tile(np.arange(5),n),
        night=times.astype(str),kind=np.tile(['APO/r']*2+['DECam/g']*3,n),
        group=np.tile(['SDSS:1:5','SDSS:2:1','A','B','C'],n),dxe=0.,dxn=0.,obs_gi=.6,
        observation_time=times,sigma_east_mas=20.,sigma_north_mas=17.,ra_deg=ra,dec_deg=dec,
        je=0.,jn=0.,other_e=1.,other_n=2.,jx=rng.normal(size=len(p))*54,jy=rng.normal(size=len(p))*54))
    from deep_pm.astrometry import years
    from deep_pm.coordinate_metric import forward_jacobian
    j=forward_jacobian(ra,dec,(1.,20.))
    sig=np.array([2900.,2789.])
    c=(j*sig[None,None,:])@j.transpose(0,2,1)
    model=[((1.,20.),None,np.zeros((5,2)),rng.normal(size=(5,48,2)))]
    for a in gaia.old.GP:g[a]=rng.normal(size=len(p))
    monkeypatch.setattr(gaia.old,'apply',lambda *args:(g[['jx','jy']].to_numpy(),
            years(times),c,j,np.zeros((len(g),48,2)),np.zeros_like(j)))
    monkeypatch.setattr(gaia.old.prod,'CTX',(None,model,None,model))
    monkeypatch.setattr(replay.grid,'lookup',lambda *args:(np.zeros((len(g),2)),np.zeros((len(g),48,2))))
    monkeypatch.setattr(replay,'CONTROL',None,raising=False)
    pm,f=replay.evaluate(g,0)
    monkeypatch.setattr(gaia,'_verify',lambda *args:(f.join(g[['jx','jy','dxe','dxn','gid']]),
        pm[pm.task=='pm'].set_index('sid')))
    ref=g[['group','ra_deg','dec_deg']].assign(q=.5)
    monkeypatch.setattr(gaia,'digest',lambda *a:None)
    monkeypatch.setattr(gaia,'read_summary',lambda *a:{'components':{'0':dict(private_table_sha=None)}})
    monkeypatch.setattr(pd,'read_parquet',lambda *a,**k:ref)
    report=gaia._validation('fresh',f,dict(sign={'source':None,'field':None},sha=None),set(),set())
    assert report['position']['n']>12
    assert report['pm']['max_T_pm_difference']<1.e-5
    assert abs(report['pm']['injection']['response_bias'][0]-1)<.01


def test_signed_join_keeps_mjd_and_aliases(tmp_path,monkeypatch):
    mock=pd.DataFrame(dict(sid=[1,1,1,2],sample='test',observation_time=[200.,202.,202.,300.],
                           group=['a','b','b','d'],ra_deg=1.,dec_deg=2.,detection_id=list('abcd'),
                           gid=['1','1','1','2'],physical_id=['p','p','p','q'],component=0,
                           jx=1.,jy=0.,dxe=0.,dxn=1.,r=18.))
    pm=pd.DataFrame(dict(sid=[1,2],task='pm',sample='test',physical_id=['p','q'],
                        Te=0.,Tn=1.,Je=0.,Jn=1.,W=[[1.,0.,0.,1.]]*2,Tvisits=[3,1]))
    j=tmp_path/'private_join.parquet'
    p=tmp_path/'private_fresh_pm.parquet'
    mock.to_parquet(j,index=False)
    pm.to_parquet(p,index=False)
    monkeypatch.setattr(gaia,'D',tmp_path)
    monkeypatch.setitem(gaia.replay.ROOTS,'fresh',tmp_path)
    visits=mock[['sid','ra_deg','dec_deg','observation_time','group','r']].copy()
    meta={'sign':{'source':gaia.digest(j)},'sha':[gaia.digest(p)]}
    x,y=gaia._verify('fresh',visits,meta)
    assert x.detection_id.nunique()==4 and y.Tvisits.sum()==4


def test_historical_camera_split():
    rng=np.random.default_rng(3)
    pairs=pd.DataFrame([dict(sid=a,origin=0,group='NSC:'+str(j),night=str(j//2),kind='DECam/i',
                             ra_deg=25.+.1*a,dec_deg=-15.,x=rng.normal(),y=rng.normal(),common=np.zeros(96))
                        for a in range(4) for j in range(6)])
    u=gaia._contrast(pairs)
    v=gaia.pairs.run(pairs)
    for k,item in u.items():
        assert item['all']['pairs']==item['by_camera']['DECam']['pairs']
        assert item['all']['pairs']==v['comparisons'][k]['primary']['pair_filters']
        np.testing.assert_allclose(item['all']['median'],v['comparisons'][k]['primary']['median'][-1])
