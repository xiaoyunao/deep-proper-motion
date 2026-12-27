
"""Synthetic math tests only; project measurements stay at NERSC."""
import numpy as np
import pandas as pd
from deep_pm.physics_v224 import bands, subtract_group, motion_offset, relative


def injected():
    n=1600
    random=np.random.default_rng(224)
    group=np.arange(n)%20
    X=pd.DataFrame(dict(kind='DECam/g',role='QSO',dc=random.normal(size=n),r=random.normal(size=n)+22,
           geom=True,magok=True,chrom=True,obs_gi=.7,pointlike=True,shape='point',fwhm=1.,
           magnitude_error_median=random.uniform(.1,.3,n),group='n'+pd.Series(group).astype(str),
           origin=group,night=group,sid=np.arange(n),w=random.uniform(1.,2.,n),
           ze=np.sin(group),zn=np.cos(group),sec_z=1.414,clipped=True,
           hee=.05,hen=0.,hne=0.,hnn=.051))
    X['e']=50*group+3*X.dc+2*(X.r-21)+16*X.dc*X.ze+X.dc*X.zn
    X['n']=-30*group-4*X.dc-3*(X.r-21)+16*X.dc*X.zn-X.dc*X.ze
    X[['post_e','post_n']]=0.
    return X


def test_fixed_intercepts_dcr():
    X=injected()
    p=bands(X)['DECam/g QSO']
    np.testing.assert_allclose(p['coefficient'][[0,1,2,3,-2,-1]],[3,-4,2,-3,16,-1],atol=1e-10)
    assert p['loo'][0]==20
    a=X.copy()
    a['kind']='APO/r'
    a[['e','n']]=0.
    assert relative(pd.concat([a,X]))['DECam/g QSO']['n']==len(X)


def test_constant_and_gradient_basis():
    j=np.tile([[1.,.2],[-.3,1.7]],(3,1,1))
    signal=motion_offset([2014.5,2015.5,2016.5],j,np.array([5.,-5.]))
    np.testing.assert_allclose(signal,[[-4.,10.],[0.,0.],[4.,-10.]])
    X=np.array([[1.,2.],[3.,4.],[5.,6.]])
    np.testing.assert_allclose(subtract_group(X,np.array([1.,3.,1.]),[0,0,1]),[[-1.5,-1.5],[.5,.5],[0.,0.]])

def test_replay_angular_closure():
    import pytest
    pytest.importorskip('duckdb')
    from deep_pm.physics_v224 import replay
    from deep_pm.astrometry import project
    n=10
    center=(144.,27.)
    a=np.linspace(-4.e-5,4.e-5,n)
    v=pd.DataFrame(dict(sid=0,physical_id='a',role='test',kind=['APO/r']*3+['DECam/g']*7,
        group=['n'+str(i) for i in range(n)],night=np.arange(n),origin='a',dc=0.,r=18.,refmag=18.,ra_deg=145+a,dec_deg=28+a,
        gi0=np.arange(n),observation_time=54000+450*np.arange(n),mue=1.,mun=1.,
        sigma_east_mas=40.,sigma_north_mas=40.,je=0.,jn=0.,pointlike=True,obs_gi=1.,magok=True,chrom=True,
        sec_z=1.2,fwhm=1.5,shape="point",ze=.2,zn=.3,magnitude_error_median=.1,p22=.001))
    y=project(v.ra_deg,v.dec_deg,center)
    v[['jx','jy']]=v[['cx','cy']]=v[['dxe','dxn']]=y
    for i in range(10):v['G'+str(i)]=1.
    m=(center,v.group.to_numpy(),np.zeros((n,2)),np.zeros((n,48,2)))
    model=dict(terms=[['DECam/g','dcr','point']],coefficient=[0.],reference_shift=np.zeros((48,1)),noise=np.zeros((48,1)))
    z=dict(geometry=[],identity_max_mas=[],step90=[],n90=0,pm_closure=[],constant=[],gradient=[])
    out,w=replay(z,None,v,m,model,True)
    assert w.shape==(1,96)
    assert np.max(abs(np.array(z['constant'][0][2:6])))<.001
    v['role']='QSO'
    out,w=replay(z,None,v,m,model,False)
    assert out.closure.max()<.001
    from deep_pm.physics_v224 import support
    assert support(out,w)['rank']['QSO']['counts'][3]==1

def test_independent_readback(tmp_path,monkeypatch):
    import pytest
    pytest.importorskip('duckdb')
    pytest.importorskip('pyarrow')
    import json
    import deep_pm.verifyphysics_v224 as check
    from deep_pm.physics_v224 import replay,digest
    from deep_pm.astrometry import project
    n=32
    center=(144.,27.)
    ids=np.repeat(np.arange(n),4)
    ix=np.arange(len(ids))%4
    a=(ix-1)*4.e-5+ids*.002
    v=pd.DataFrame(dict(sid=ids,physical_id=['target'+str(i) for i in ids],role='test',
        kind=np.where(ix==0,'APO/r','DECam/g'),member=True,component=0,
        group=['n'+str(i) for i in ix],night=ix,origin='a',dc=0.,r=18.,refmag=18.,ra_deg=145+a,dec_deg=28+a,
        gi0=ix,observation_time=54000+1450*ix,mue=1.,mun=1.,
        sigma_east_mas=40.,sigma_north_mas=46.,je=0.,jn=0.,pointlike=True,obs_gi=1.,magok=True,chrom=True,
        sec_z=1.2,fwhm=1.5,shape='point',ze=.2,zn=.3,magnitude_error_median=.1,p22=.001))
    y=project(v.ra_deg,v.dec_deg,center)
    v[['jx','jy']]=v[['cx','cy']]=v[['dxe','dxn']]=y
    rng=np.random.default_rng(224)
    for i in range(10):v['G'+str(i)]=rng.normal(size=len(ids))
    m=(center,v.group.to_numpy()[:4],np.zeros((4,2)),rng.normal(size=(4,48,2)))
    model=dict(terms=[['DECam/g','dcr','point']],coefficient=[0.],reference_shift=np.zeros((48,1)).tolist(),noise=np.zeros((48,1)).tolist())
    z=dict(geometry=[],identity_max_mas=[],step90=[],n90=0,pm_closure=[],constant=[],gradient=[])
    out,w=replay(z,None,v,m,model,True)
    d=tmp_path
    pred=d/'private_gaia_predictions.parquet'
    pd.DataFrame(dict(physical_id=out.physical_id,z_e=1.,z_n=-.5)).to_parquet(pred)
    pd.concat([out[['physical_id']],w],axis=1).to_parquet(d/'private_gaia_sync.parquet')
    out.to_parquet(d/'private_truth.parquet')
    (d/'public').mkdir()
    (d/'public/physics_external.json').write_text(json.dumps({'source':{pred.name:digest(pred)}}))
    (d/'v2.12').mkdir()
    (d/'v2.12/lock.json').write_text(json.dumps({'model':model}))
    monkeypatch.setattr(check,'reference',lambda *_:m)
    monkeypatch.setattr(check,'panel',lambda *args,**kw:v)
    assert check.recheck(d,d)['n']==n

def test_held_proxy_obeys_role_and_mutual_uniqueness(tmp_path):
    import pytest
    pytest.importorskip('pyarrow')
    from deep_pm.physheld_v224 import matches
    z=pd.DataFrame(dict(role=['dev']*4+['control'],held=True,reserve=False,physical_id=list('abcde'),
                        r=[19.,20.,21.,22.,21.],ra_deg=[1.,2.,2.+1e-6,3.,4.],dec_deg=0.))
    z.to_parquet(tmp_path/'private_roles.parquet')
    z.to_parquet(tmp_path/'private_index.parquet')
    src=pd.DataFrame(dict(sid=[1,2,3,4,5],ra0=[1.,2.,3.,3.+1e-6,4.],dec0=0.))
    kept,summary=matches(tmp_path,src)
    assert summary==dict(raw=5,near=4,unique=1,valid=1)
    assert kept.physical_id.tolist()==['a']
