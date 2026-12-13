import numpy as np
from deep_pm.closure_schur_v210 import response,regauge,shifts
from deep_pm.full_reference_solver import SchurProblem
from deep_pm.coordinate_metric import sky_basis,forward_jacobian
from deep_pm.closure_scope_v210 import locate,index_bounds

def test_frozen_response_and_gauge():
    rng=np.random.default_rng(9)
    ptr=np.arange(0,61,3)
    g=np.array([rng.choice(6,3,replace=False) for _ in range(20)]).ravel().astype('i4')
    p=np.tile([.4,.1,.3],(60,1))
    w=rng.uniform(.2,1,len(g))
    y=rng.normal(size=(len(g),2))
    delta=rng.normal(size=y.shape)
    band=np.array([0,1,0,1,-1,-1])
    delta[band[g]<0]=0
    (x,err),diff=response(ptr,g,p,w,delta,band,2)
    def fit(a):
        return SchurProblem(ptr,g,p,a,w,len(band)).solve()[0]
    c=np.array([-3.,1.6])
    expected=fit(y-delta*c[band[g],None])
    np.testing.assert_allclose(regauge(fit(y),x@c,band>=0),regauge(expected,0,band>=0),atol=1.e-7)
    assert diff<1.e-9 and max(err)<1.e-7

def test_geometry_signs_and_wrap():
    ra,dec=np.array([0.]),np.array([0.])
    z=np.array([[1.,1.,0.],[1.,0.,1.]])/np.sqrt(2.)
    a=shifts(np.array([0,2]),np.array([0,1]),sky_basis(ra,dec),forward_jacobian(ra,dec,(0.,0.)),z,np.array([1.7]))
    np.testing.assert_allclose(a,np.eye(2))
    ptr,idx=index_bounds(np.array([[-1,0,89,90]]),1)
    norms=np.array([[[1.,0.,0.]]*4])
    positions=locate(np.array([359.9,.1,15.]),np.zeros(3),ptr,idx,norms,np.zeros((1,4)),
        np.array([[359.,361.,-1.,1.]]),ptr,idx,1)
    assert list(positions)==[3,3,0]

def test_joint_posterior_and_gauge():
    from deep_pm.closure_model_v210 import posterior
    from deep_pm.chromatic_model_v29 import names
    V=np.array([[[.01,.002],[.002,.04]],[[1,.02],[.02,1.5]]])
    S=np.array([[.07,.02],[.02,.1]])
    obs=np.array([[.5,.8],[.5,.8]])
    m,c=posterior(obs,V,S,np.zeros(2))
    assert np.all(abs(m[1])<abs(m[0]))
    for vi,ci in zip(V,c):
        np.testing.assert_allclose(ci,np.linalg.inv(np.linalg.inv(vi)+np.linalg.inv(S)))
    kinds=['APO/r','DECam/r']
    assert ('APO/r','dcr') not in names(kinds,'fixed')
    assert ('APO/r','dcr') in names(kinds,'free')
    assert ('APO/r','be') in names(kinds,'combined')
    assert ('APO/r','me') not in names(kinds,'combined')
    assert ('DECam/r','me') in names(kinds,'combined')

def test_native_history_and_surveys():
    import duckdb
    from deep_pm.closure_members_v210 import SQL
    with duckdb.connect() as db:
        db.execute("""create view s as select 1 physical_id,['SDSS:1:5:1:1','NSC:m'] ids,
                       ['00000004:00000000','0'] native_flag_words;
          create view zone as select 1 physical_id,1 phot_only_r_count,'23' mag;
          create view calibrated as select '1:5' grp;create view q as select 1 physical_id,2 q""")
        assert db.sql(SQL).fetchone()==('23',True,'all_native_bad',1,1)

def test_even_sample_and_paired_independence():
    import pandas as pd
    from deep_pm.closure_decision_v210 import measures
    from deep_pm.closure_readout_v210 import pairs
    assert measures(np.array([[1.,1.],[3.,3.]]))['median']==[1.,1.]
    f=pd.DataFrame({'mode':['joint_multi_epoch']*3,'zone':[3,3,1],'r':[21.1]*3,
            'pm_e':[0]*3,'pm_n':[0]*3,'xiao_pm_e':[1,np.nan,1],'xiao_pm_n':[1,np.nan,1],
            'nsc_pm_e':[np.nan,1,2],'nsc_pm_n':[np.nan,1,2]})
    result={(x['region'],x['mode']):x for x in pairs(f)}
    assert result['inside','all']['xiao']['ours']['n']==1
    assert result['inside','all']['three']['ours']['n']==0
    assert result['footprint','all']['nsc']['ours']['n']==2
