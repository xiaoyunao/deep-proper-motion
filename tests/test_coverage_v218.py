"""Fixed-member conditional coverage, with known off-diagonal contributions."""
import json
import numpy as np
import pandas as pd
import pytest

from deep_pm.stellar_coverage_v218 import run

COEFF = dict(sdss=30.,nsc=40.,eta=20.)


def sample():
    i = np.arange(60)
    return pd.DataFrame(dict(sid=i,task='pm',sample='QSO',physical_id=i,
        pointlike=True,r=21.5,origin=i%6,early=i%7,late=i%3,nruns=1+i%2,nnights=4,
        repeat=i%2==1,Te=4.5,Tn=-4.8,W=[[25.,0.,0.,25.]]*60,
        Gsd=[[.01,0.,0.,0.]]*60,Gns=[[0.,0.,0.,.01]]*60,
        Goff=[[0.,0.,0.,.02] if j%2 else [0.,0.,0.,0.] for j in i]))


def test_same_denominator_and_paired_intervals():
    f = sample()
    result=run(f, COEFF)
    json.dumps(result,allow_nan=False)
    q=result['tasks']['pm']['QSO']['21']['point']
    assert q['n']==q['pointlike']==60
    assert q['W']['sigma']==[5.,5.]
    assert q['F']['sigma']==[3.,4.]
    assert q['N']['c1']==[0.,.5]
    assert q['W']['c1']==[1.,1.]
    assert q['F']['c1']==[0.,0.]
    np.testing.assert_allclose(q['paired']['WF']['ddev1'],2*.6827-1.)
    np.testing.assert_allclose(q['ci_origin']['WF']['dc1'],-1.)
    assert 'ci_late' not in q
    cells=result['tasks']['pm']['pooled']['all']
    assert cells['repeat']['N']['c1']==[0.,1.]
    assert cells['no_repeat']['N']==cells['no_repeat']['F']
    assert cells['single_run']['n']==cells['multi_run']['n']==30


def test_ineligible_shapes_held_and_external_pm():
    f=sample()
    f.loc[:29,'pointlike']=False
    g=f.assign(sample='GPS1+',sid=f.sid+60,physical_id=f.sid+60)
    h=g.assign(task='nsc',physical_id=None,test_group=f.origin)
    galaxy=f.assign(sample='held',sid=f.sid+120,physical_id=f.sid+120,pointlike=True)
    q=run(pd.concat([f,g,h,galaxy]),COEFF)
    assert q['excluded_external_pm']==60
    pm=q['tasks']['pm']
    assert 'GPS1+' not in pm
    assert 'F' not in pm['held']['all']['all']
    assert pm['pooled']['all']['all']['n']==30
    assert pm['QSO']['all']['all']['F']['c1']==[.5,.5]
    assert 'N' not in pm['QSO']['21']['other']
    assert q['tasks']['nsc']['GPS1+']['all']['all']['n']==60
    assert 'ci_test_group' in q['tasks']['nsc']['pooled']['all']['all']


def test_input_checks_and_2d_covariance():
    f=sample().assign(Te=4.,Tn=-4.)
    with pytest.raises(ValueError,match='Duplicate'):
        run(pd.concat([f,f]),COEFF)
    with pytest.raises(ValueError,match='Invalid fixed'):
        run(f,dict(COEFF,eta=43))
    with pytest.raises(ValueError,match='Non-positive'):
        run(f.assign(W=[[25.,26.,26.,25.]]*len(f)),COEFF)
    g=f.assign(W=[[25.,24.,24.,25.]]*len(f))
    q=run(g,dict(sdss=50,nsc=50,eta=0))['tasks']['pm']['QSO']['all']['point']
    assert q['N']['c1']==[1,1]
    assert q['N']['ellipse95']==0.
