import numpy as np
import pandas as pd
from deep_pm.unified_model_v212 import support,design
from deep_pm.unified_develop_v212 import cross,loo

def test_survey_support_is_separable():
    f=pd.DataFrame(dict(physical_id=list('abcde'),survey=['NSC']*4+['SDSS'],shape=['point','point','extended','point','point'],
         obs_gi=[1.,np.nan,1.,1.,1.],r=[np.nan,22.,22.,22.,22.],magnitude_error_median=.1,
         p22=.01,ze=[1.,1.,1.,np.nan,1.],zn=0.,sec_z=1.41,kind=['DECam/g']*4+['APO/r']))
    a=support(f)
    t=[('DECam/g',u,'point') for u in ('dcr','ce','mn')]+[('DECam/g','dcr','galaxy')]
    x=design(a,t)
    np.testing.assert_allclose(x[:,0,0],[.3,0,0,0,0])
    np.testing.assert_allclose(x[:,0,1],[.3,0,0,.3,0])
    np.testing.assert_allclose(x[:,1,2],[0,1,0,1,0])
    np.testing.assert_allclose(x[:,0,3],[0,0,.3,0,0])
    assert np.isfinite(x).all()

def test_nights_exclude_every_visit():
    f=pd.DataFrame({'physical_id':['a']*4,'night':[0,0,1,2]})
    v=np.array([[10.,11.,20.,30.]]).T
    np.testing.assert_allclose(cross(v,f).ravel(),[-15,-14,3,30-41/3])

def test_irregular_free_motion_held_prediction():
    t=np.array([2000.,2001.,2013.,2014.,2016.,2018.])
    v=np.column_stack([t,t**2/100.])
    c=np.repeat(np.array([[[800.,50.],[50.,500.]]]),len(t),axis=0)
    a=np.array([1.,-1.])+t[:,None]*np.array([.2,-.3])
    r,d,e,n=loo(v,t,c,a,t>2001.)
    np.testing.assert_allclose(d,0,atol=1e-9)
    np.testing.assert_allclose(e,0,atol=1e-9)
    np.testing.assert_allclose(n,0,atol=1e-9)

def test_new_fit_matches_original_state_and_draws():
    from deep_pm.unified_fit_v212 import fit
    from deep_pm.production_targets_v27 import fit_row
    rng=np.random.default_rng(88)
    x=rng.normal(size=(5,2))*23.
    t=np.array([2002.,2016.,2016.5,2017.,2019.])
    j=np.broadcast_to(np.eye(2),(5,2,2))
    c=j*3400.
    g=np.arange(5)
    group=np.array(list('abcde'))
    d=rng.normal(size=(5,48,2))
    survey=np.array(['SDSS']+['NSC']*4)
    center=(42.,23.)
    a=fit(x,t,c,j,g==0,group,center,d,d*0,np.zeros_like(j))
    b=fit_row(g,(survey,g*0,g,x,t,c,j*900,t,t,group),[(center,None,None,d,None,'mock')])
    np.testing.assert_allclose(a[:4],[b[k] for k in ['ra_deg','dec_deg','pm_e','pm_n']])
    np.testing.assert_allclose(a[4],b['cov4'],atol=1.e-9)
    extra=fit(x,t,c,j,g==0,group,center,d,-d,np.ones_like(j))
    np.testing.assert_allclose(extra[8]+extra[10]+extra[11],0.,atol=1.e-10)
    np.testing.assert_allclose(extra[9],0.,atol=1.e-10)

def test_batch_preserves_uncalibrated_and_magnitude_only_members(monkeypatch):
    from deep_pm import unified_fit_v212 as uf
    from deep_pm.io import read_summary
    from pathlib import Path
    model=read_summary(Path(__file__).parents[1]/'results/summary/v212_lock.json')['model']
    src=pd.DataFrame(dict(physical_id=['a','b'],fit_ids=[['a1','a2'],['b1','b2']],pm_e=0.,pm_n=0.,
                          r=[22.,np.nan],magnitude_error_median=[.12,np.nan]))
    raw=pd.DataFrame(dict(survey='NSC',ra_deg=180.,dec_deg=1.,time_scale='TT',instrument='c4d',morphology=1.,
        observation_time=[57152.1,58000.2]*2,band=['g','z']*2,sigma_east_mas=52.,sigma_north_mas=32.,
        exposure_id=['A','B']*2,detector_id='1',gi=np.nan,var_gi=np.nan),index=['a1','a2','b1','b2'])
    m=[((180.,1.),None,np.zeros((2,2)),np.zeros((2,48,2)),None,'sha')]
    monkeypatch.setattr(uf,'locate',lambda ra,dec:np.ones(len(ra)))
    result,parity=uf.batch(src,raw,({'A':(0,0),'B':(0,1)},m,model,(),m))
    assert result.n_k.tolist()==[0,0] and result.n_m.tolist()==[2,0]
    assert result.pm_n.iloc[0]!=0. and abs(result.pm_n.iloc[1])<1.e-8
    assert parity<1.e-8

def test_empty_photometry_is_numeric(tmp_path):
    from deep_pm.sdss_colour_cov_v26 import measured_colours
    a=measured_colours([],tmp_path)
    f=pd.DataFrame({'detection_id':['NSC:7']}).join(a,on='detection_id')
    assert np.isnan(np.sqrt(f.var_gi.to_numpy())).all()
    assert f.gi.isna().all() and f.gi.dtype.kind=='f'

def test_roundoff_only_at_extrapolated_rank_limit():
    import pytest
    from deep_pm.unified_fit_v212 import stable_output
    s=np.array([1.e10,1.e7,100.,5.])
    v=np.outer(s,s)
    new,flag=stable_output(v,s)
    assert flag
    np.linalg.cholesky(new/s[:,None]/s)
    np.testing.assert_array_equal(new.diagonal(),v.diagonal())
    assert np.max(abs(new/v-1))<3.e-14
    v[0,1]=v[1,0]=v[0,1]*1.00001
    with pytest.raises(np.linalg.LinAlgError):stable_output(v,s)

def test_one_entry_with_mixed_roundoff_versions(monkeypatch,tmp_path):
    import duckdb
    from deep_pm import unified_release_v212 as entry
    from deep_pm.io import save_json,digest
    w=tmp_path/'v2.12'
    old=tmp_path/'v2.11/release.json'
    d=w/'production/delta'
    d.mkdir(parents=True)
    old.parent.mkdir()
    save_json(old,{})
    monkeypatch.setattr(entry,'BASE',digest(old))
    db=duckdb.connect()
    monkeypatch.setattr(entry,'previous',lambda b:db)
    a={k:0 for k in entry.REVISED}
    a.update(physical_id=['aa','bb','cc'],status=['finite','finite','unresolved'],mode='joint_multi_epoch',
             pmra=0.,pmdec=0.,reference_model_sha='old',main_sky=False,main_joint=False,
             registered_position=False,sdss_scan=False,outside_registered_epoch=True,
             extra_dcr_applied=False,catalogue_version='old',adopted_model_sha='before',
             source_checkpoint_sha='receipt',adopted_position_model='base',chromatic_support='base')
    db.register('tab',pd.DataFrame(a))
    db.execute('CREATE TEMP VIEW master AS SELECT * FROM tab')
    for i,k in enumerate(['aa','bb']):
        row={n:1 for n in entry.REVISED}
        row.update(physical_id=k,pm_e=i+2,scan_zone=3,component=0,n_k=i,n_l=0,n_m=1,n_core=1,
          colour_support=bool(i),mag_support=True,pointlike=True,obs_gi=None,photometric_var=[1,2],
          direct_coefficient_var=[3,4],reference_coefficient_cross=[-1,-2])
        if i:row['cov_roundoff']=True
        pd.DataFrame([row]).to_parquet(d/(k+'.parquet'))
    save_json(w/'lock.json',{})
    save_json(d.parent/'private_state_manifest.json',dict(files={f.name:digest(f) for f in d.glob('*.parquet')}))
    save_json(d.parent/'reference.json',dict(components=[dict(component=0,sha='frame')]))
    info=dict(parent=entry.BASE,inputs={k:digest(w/k) for k in ['production/reference.json','lock.json']})
    with entry.connect(tmp_path,info) as master:
        assert master.sql('select pmra,main_joint,extra_dcr_applied,covariance_roundoff,reference_model_sha from master order by physical_id').fetchall()==[
            (2,True,False,False,'frame'),(3,True,True,True,'frame'),(0,False,False,False,'old')]

def test_bucket_audit_and_motion_replacement(tmp_path,monkeypatch):
    import duckdb
    from deep_pm import unified_closure_v212 as closure
    from deep_pm.io import save_json,digest,read_summary
    b=tmp_path
    w=b/'v2.12'
    delta=w/'production/delta'
    prior=b/'v2.10/scope'
    spectra=b/'v2.9/adopted/v2.8/adoption/science/private_spectra.parquet'
    for folder in [delta,prior,spectra.parent,b/'v2.11']:folder.mkdir(parents=True)
    monkeypatch.setenv('TMPDIR',str(b))
    with duckdb.connect() as db:
        names=dict(db.sql('select hash(i::varchar)%32,min(i::varchar) from range(1000)t(i) group by 1').fetchall())
    names[32]='motion'
    files={}
    parts={}
    for i,name in names.items():
        u=dict(physical_id=name,mode='joint_two_epoch',zone=3,status='finite',r=22.,span_years=8.,
               sdss_runs=1,nsc_nights=1,nsc_member=True,held=None,se_e=1.,se_n=1.)
        z=dict(physical_id=name,scan_zone=3,pm_e=1.,pm_n=2.,ra_deg=1.,dec_deg=2.,dominant_group='A',
               component=0,pointlike=True,obs_gi=.9,colour_support=True,mag_support=True,n_core=1,n_k=1,n_m=1,n_l=1,
               cov4=np.eye(4).ravel(),reference_used=False,sdss_var=[.5,.5],nsc_var=[.25,.25],floor_var=[.25,.25],
               shared_reference_var=[0.,0.],photometric_var=[0.,0.],direct_coefficient_var=[0.,0.],
               reference_coefficient_cross=[0.,0.])
        p=prior/f'{i}.parquet'
        pd.DataFrame([u]).to_parquet(p)
        parts[p.name]=digest(p)
        p=delta/(name+'.parquet')
        pd.DataFrame([z]).to_parquet(p)
        files[p.name]=digest(p)
    save_json(delta.parent/'private_state_manifest.json',dict(files=files))
    save_json(prior/'scope.json',dict(parts=parts,area=1.))
    save_json(prior.parent/'release.json',dict(scope=digest(prior/'scope.json')))
    pd.DataFrame(dict(external=['motion'],valid=[True])).to_parquet(spectra)
    save_json(b/'v2.11/pairs.json',dict(spectra=digest(spectra)))
    pd.DataFrame(dict(ground_id=list(names.values()),matched=True)).to_parquet(b/'v2.11/private_X.parquet')
    save_json(b/'v2.11/external_inputs.json',dict(X='mock'))
    monkeypatch.setattr(closure,'summary',lambda b:True)
    monkeypatch.setattr(closure,'FINITE',33)
    monkeypatch.setattr(closure,'PARENT',33)
    closure.audit(b)
    assert read_summary(w/'summary.json')['main_joint']==33

def test_signed_population_and_external_denominators():
    from pathlib import Path
    from deep_pm.io import read_summary
    root=Path(__file__).parents[1]/'results/summary'
    def read(label):
        return read_summary(root/f'v212_{label}.json')
    summary=read('summary')
    counts=read('applied')['rows']
    assert sum(r['n'] for r in counts)==summary['finite']==read('cost')['rows']
    assert sum(r['n'] for r in counts if r['mode'].startswith('joint') and r['zone']==3)==summary['main_joint']
    assert all(r['direct_k']<=r['eligible_band'] and r['direct_l']<=r['points']
               and r['direct_m']<=r['points'] for r in counts)
    p=read('pairs')
    assert p['confirmation']['registered_field']['field_n']==read('endpoint')['field_n']
    assert p['confirmation']['frozen']['n']==read('endpoint')['joint']['n']
    for h in p['rows']:
        assert h['ours']['n']==h['before']['n']==h['external']['n']
        if h['comparison']=='xiao':
            assert h['mode'] in ('joint_two_epoch','joint_multi_epoch')
    assert {r['mag'] for r in p['rows'] if r['comparison']=='xiao' and
            r['mode']=='joint_multi_epoch' and r['mag']>=21}=={21,22,23}
    for h in read('stellar').values():
        for z in h:
            assert z['base']['n']==z['adopted']['n']==z['main_n']
            assert z['main_n']<=z['all_parent']['position']['k']<=z['all_parent']['parent']
