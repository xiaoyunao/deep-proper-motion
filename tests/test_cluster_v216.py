"""Synthetic unit tests for the cluster application, never used as science inputs."""
import numpy as np
import pandas as pd
import pytest
from deep_pm import stellar_cluster_v216 as cluster


def test_mutual_rejects_close_competitor():
    a = cluster.unit([0, 1, 2, 3], [60]*4)
    b = cluster.unit([359.9999, 1, 1.0003, 2.00045, 3], [60]*5)
    i,j = cluster.reciprocal(a,b)
    assert list(i) == [0,3]
    assert list(j) == [0,4]


def fixture():
    rng = np.random.default_rng(4)
    n = 240
    t = pd.DataFrame(dict(physical_id=np.arange(n), on=np.arange(n)<200,
        cmd_mag=18.5+3*((np.arange(n)//8)%2), cmd_ra=rng.normal(211.36,.11,n),
        cmd_R=rng.uniform(.075,.21,n), sector=np.arange(n)%4))
    t['stratum']=t.sector+4*t.cmd_R.ge(.145).astype(int)
    t['faint']=t.cmd_mag.ge(21)
    f = pd.DataFrame(dict(physical_id=np.arange(n),sid=np.arange(n),early=np.arange(n)%7,
        late=np.arange(n)%9, origin=np.arange(n)%5,mode='joint',sample='cluster',zone=3,
        strict=True,Je=3.-t.faint, Jn=0., Le=3.-t.faint*.5, Ln=0.))
    d=rng.normal(0,1,(48,2))
    for m in 'JL':
        f[m+'draw']=[d.ravel()]*n
        f[m+'cov']=[(np.cov(d.T)+np.eye(2)).ravel()]*n
    return t,f


def test_common_does_not_average_down():
    t,f=fixture()
    y=cluster._arrays(f,'J')
    mean=cluster.moment(y,np.ones(len(f))/len(f))
    assert np.allclose(mean['common'],np.cov(y[2][0].T))
    assert np.allclose(mean['independent'],np.eye(2)/len(f))
    f['Jcov']=[np.zeros(4)]*len(f)
    with pytest.raises(ValueError):
        cluster._arrays(f,'J')


def test_signed_contrast_and_growth():
    t,f=fixture()
    result=cluster.run(f,t,read_phot=False)
    assert result['joint']==len(f)
    for method in ['matched','background','raw']:
        j=result['contrast'][method]['J']
        assert np.allclose(j['delta']['common'],0)
        assert np.allclose(j['delta']['mean'],[-1.,0])
        assert np.isclose(result['contrast'][method]['L']['norm_change'],-.5)
    for row in result['growth']:
        i,c,all_,split,obs=row['J']['radial_rms']
        assert np.isclose(i,split)
        assert np.isclose(i**2,2./row['n'])
        assert np.isclose(i*i+c*c,all_**2)
        assert obs<1.e-8
    f['strict']=False
    assert cluster.run(f,t,read_phot=False)['contrast']['raw']=={}


def test_inject_does_not_drop_old_targets():
    from types import SimpleNamespace
    x,_=fixture()
    def old_labels():
        return pd.DataFrame({'sample':['old','QSO']},
                            index=pd.Index([x.physical_id.iat[0],-1],name='physical_id'))
    inputs=SimpleNamespace(LIMITS={},labels=old_labels)
    cluster.inject(inputs,x)
    new=inputs.labels()
    assert new.index.is_unique and (new['sample']=='cluster').sum()==len(x)
    assert new.loc[-1,'sample']=='QSO'
    assert inputs.LIMITS['cluster']>=len(x)


def test_metadata_selection_without_motion_columns(tmp_path, monkeypatch):
    import json
    b=tmp_path
    def path(name):
        p=b/name
        p.parent.mkdir(exist_ok=True,parents=True)
        return p
    p=path('v2.0/ngc_photometry/private_photometric_parent.csv.gz')
    opt=pd.DataFrame(dict(ra=[211.3637,211.3637],dec=[28.6344,28.9344],
                 r0=[20.,22.],color=[.2,.4],cmd_v20=[True,True],radius=[.10,.41]))
    opt.to_csv(p,index=False)
    config=p.parent/'sample_registration.json'
    config.write_text('{}')
    monkeypatch.setattr(cluster,'CMD_SHA',cluster.digest(config))
    path('v2.4/joint/registration/private_full_coordinate_plan.json').write_text(json.dumps(
        {'cores':[dict(core='b0',source=str(b),spec=dict(ra=[211,212],dec=[28,29]))]}))
    path('detections.csv').touch()
    d=path('v2.12/production/delta/b0.parquet')
    f=pd.DataFrame(dict(physical_id=['0','1'],ra_deg=opt.ra,dec_deg=opt.dec,scan_zone=3))
    f.to_parquet(d,index=False)
    d.with_suffix('.json').write_text(json.dumps({'sha':cluster.digest(d)}))
    path('v2.12/production/owners/b0.parquet').touch()
    f.assign(status='finite',r=opt.r0,span_years=8.,mode='joint').to_parquet(path('v2.7/main-production/origins/b0.parquet'))
    pd.DataFrame(dict(survey=['SDSS','NSC'],group=['sd:0:1','ns:2'],is_holdout=False,
        observation_time=[52200.,56000.],band=['r','i'],reference=1)).to_parquet(path('v2.6/visits/b0.parquet'))
    info=cluster.preflight(b)
    assert info['entries']['b0']['targets']==2
    assert info['fields']['ngc5466']['joint']==2
    assert cluster.frozen(b).on.sum()==1
