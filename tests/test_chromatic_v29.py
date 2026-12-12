import pandas as pd
import numpy as np
from deep_pm.chromatic_model_v29 import design, features, names, regress, residualize
from deep_pm.chromatic_visits_v29 import role

def example():
    rng=np.random.default_rng(801)
    ids=np.repeat(np.arange(300),9)
    group=np.tile(np.arange(9),300)
    early=group<3
    colour=rng.normal(.55,.2,300)[ids]
    f=pd.DataFrame(dict(physical_id=ids,night=group,group=group,cell=ids%5,
                survey=np.where(early,'SDSS','NSC'),kind=np.where(early,'APO/r','DECam/g'),
                sec_z=1.2,ri=colour,gi=1.3*colour,r=rng.normal(21,1,300)[ids],
                ze=np.sin(group),zn=np.cos(group),dec_deg=5.,sigma_east_mas=10.,sigma_north_mas=12.))
    return features(f)

def test_gauge_and_signed_response():
    f=example()
    kinds=['APO/r','DECam/g']
    terms=names(kinds,'joint')
    assert terms[0]==('APO/r','dcr') and len(terms)==6
    beta=np.array([-7.,5.,3.,-2.,6.,-3.])
    y=design(f,terms)@beta
    f[['east','north']]=y+f.physical_id.to_numpy()[:,None]*.05+f.group.to_numpy()[:,None]*10.
    fit,_=regress(f,kinds,'joint')
    assert fit['rank']==len(terms)
    np.testing.assert_allclose(fit['coefficient'],beta,atol=1e-6)
    f['supported']=False
    assert np.all(design(f,terms)==0)

def test_demeaning_removes_only_static_part():
    f=example()
    x=np.column_stack([f.dc,f.dc*f.ze])
    out,_=residualize(x,np.ones(len(f)),[f.physical_id.to_numpy(),f.group.to_numpy()])
    assert np.std(out[:,1])>.05
    assert set(role(i) for i in range(100))=={'train','dev','final'}

def test_rigid_shifts_and_paired_sign():
    from deep_pm.chromatic_endpoints_v29 import delta
    a=np.array([[2.,3.],[1.,4.],[3.,2.]])
    np.testing.assert_allclose(delta(a,a,np.ones(len(a))),0)
    assert delta(a,a-.2,np.ones(len(a)))[0]<0

def test_ragged_weighted_projection():
    rng=np.random.default_rng(991)
    a=rng.integers(0,130,1000)
    b=rng.integers(0,220,1000)
    w=rng.uniform(.1,1,len(a))
    x=rng.normal(size=(len(a),7))
    u,err=residualize(x,w,[a,b])
    assert err<1.e-6
    for code in (a,b):
        for y in u.T:
            assert np.max(abs(np.bincount(code,y*w)))<3.e-5

def test_actual_inclusion_and_original_holdout():
    from deep_pm.chromatic_motion_v29 import INCLUSION, extra_mask
    from deep_pm.motion_adoption_v28 import control_gate
    seeds=pd.Series(['s'+str(i) for i in range(5000)])
    rank=pd.util.hash_pandas_object(seeds,index=False).to_numpy()%16
    for k,n in [('gaia_seed',4),('nsc',2),('gaia_holdout',1)]:
        np.testing.assert_array_equal(extra_mask(seeds,pd.Series([k]*len(seeds))),(rank>0)&(rank<n))
    f=pd.DataFrame(dict(route='ground',trial='actual',outcome='eligible_for_global_competition',
                        speed=350.,physical_id=seeds[:3569],seed=seeds[:3569]))
    assert not control_gate(f,f)[1]
    record,accepted=control_gate(f,f,INCLUSION)
    assert len(accepted)==3569
    assert abs(record[2]['conditional_false_fraction_upper']-.00827)<.00001

def test_reproduces_motion_and_perturbs_epochs():
    from deep_pm import chromatic_pilot_v29 as cp
    f=example().iloc[:9].copy()
    for k,v in dict(component=0,gi0=0,role='final',sample='QSO',refmag=21.,test_group=False,
             test_sky=False,span_years=10.,origin='x',reference_model_sha='a',ra_deg=90.,dec_deg=20.,
             observation_time=51000+np.arange(9)*400,cx=0.,cy=0.,pm_e=0.,pm_n=0.,
             magnitude_error_median=.1,var_ri=.01,var_gi=.01,cov_ri_gi=.002).items():
        f[k]=v
    refs=[((90.,20.),None,None,np.zeros((1,48,2)),None,'a')]
    variant=dict(terms=[('DECam/g','dcr')],coefficient=[5.])
    variant.update(reference_shift=np.zeros((48,1)),noise=np.zeros((48,1)))
    delta=design(f,variant['terms'])@variant['coefficient']
    cp.FIT=f,None,refs,{'dcr':variant},dict(dcr=delta,colour=delta,mag=delta),design(f,variant['terms']),True
    result=cp.refit_block([(0,np.arange(9))])[0]
    assert result['discrepancy']==0 and result['se_e']>0 and result['dcr_linear_error']<.001
    cp.FIT=None


def test_shared_support_skips_unmatched_sky_bins():
    from deep_pm.chromatic_transfer_v29 import matched_fields
    f=pd.DataFrame(dict(cell=np.repeat([1,2],60),refmag=21.,obs_gi=.5,seeing=1.4,
        span_years=12.,visits=8,blue=.4,early=1,major='DECam',run='x',night='n',
        pm=np.repeat([1.,5.],60)))
    f.loc[:19,'obs_gi']=1.
    result=matched_fields(f,['pm'])
    assert len(result)==2 and result[0]['mass']==40
    np.testing.assert_allclose(result[0]['sky']['standardized'],[1.])
    assert result[0]['other']['n']==60


def test_shared_astrometric_inputs_affect_error_interpretation_only():
    from deep_pm.chromatic_verify_v29 import uncertainty
    f=pd.DataFrame(dict(matched=[True,True,False],shifted=False,speed=20.,dm_e=[5.,-5.,np.nan],
       dm_n=[6.,-6.,np.nan],error_e=4.,error_n=4.,master_e=4.,master_n=4.))
    res=uncertainty(f)
    assert res['vector']['n']==3 and res['errors']==2
    assert res['rho_sensitivity'][0]['axes_1sigma'][0]==1
    assert res['rho_sensitivity'][-1]['axes_1sigma'][0]==0


def test_unknown_group_kept_without_counting_an_extra_night(monkeypatch):
    from concurrent.futures import ThreadPoolExecutor
    # Production uses Linux fork for read-only arrays. macOS defaults to spawn.
    monkeypatch.setattr('deep_pm.chromatic_endpoints_v29.ProcessPoolExecutor', ThreadPoolExecutor)
    from deep_pm.chromatic_endpoints_v29 import endpoint
    i=np.arange(1200)
    x=np.sin(i)
    y=np.cos(i)
    f=pd.DataFrame(dict(physical_id=i,run=i%63,night=i%67,cell=i%20,
          refmag=21.4+(i//20)%2,obs_gi=.4,ok=True,basee=x,basen=y,dcre=x,dcrn=y))
    f.loc[:1,'night']=np.nan
    ans=endpoint(f,'dcr',2,draws=4)
    assert ans['field_n']==len(f) and ans['unlabelled_block']==dict(run=0,night=2)
    assert ans['by_mag']['21']['nights']==67 and not ans['passed']


def test_support_only_on_unchanged_pilot(tmp_path,monkeypatch):
    from deep_pm.chromatic_stage_v29 import checked_master
    from deep_pm.io import digest
    import duckdb
    db=duckdb.connect()
    db.execute("CREATE TEMP VIEW master AS SELECT range AS physical_id FROM range(5)")
    monkeypatch.setattr("deep_pm.motion_master_v28.open_master", lambda _: db)
    path=tmp_path/'private_trial_support.parquet'
    pd.DataFrame(dict(physical_id=[0,1,2,3],tested_visits=3,model_visits=[0,0,1,3],
                      observed_colours=[False,True,True,True])).to_parquet(path)
    with checked_master(tmp_path,{'trial_support':digest(path)}) as conn:
        got=conn.sql('SELECT trial_colour_support FROM master ORDER BY physical_id').fetchdf()
        assert got.iloc[:,0].tolist()==['missing_colour','outside_domain','partial','supported','not_tested']
