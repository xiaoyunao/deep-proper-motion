from pathlib import Path
import json,runpy
import numpy as np
import pytest
from deep_pm import stellar_work_v221 as w, stellar_stats_v221 as st
base=Path(__file__).parents[1]

def data(name):return json.loads((base/'results/summary'/('v221_'+name+'.json')).read_text())

@pytest.mark.parametrize('h',[.001,.002])
def test_signed_reference(h):
    t=np.arange(4)-1.5
    g=np.eye(4)-np.ones((4,4))/4
    s=g-np.outer(t,t)/(t@t)
    P,F,_=w.projectors(6*s,6*g,t)
    R=np.eye(4)-F@(6*g)
    def correct(stars,galaxies):
        return R@P@s@stars.sum(0)+F@g@galaxies.sum(0)
    rng=np.random.default_rng(221)
    y=rng.normal(size=(6,4,2))
    for drift in [t,np.array([1,-1,-1,1])]:
        for axis in np.eye(2):
            d=drift[:,None]*axis
            for a,b in [(1,1),(1,0),(0,1)]:
                def fit(e):return -e*b*d-correct(y-a*e*d,y-a*e*d)
                new=-b*d-w.residual(a*d,0,0,False)
                old=-b*d-w.residual(a*d,0,0,True)
                np.testing.assert_allclose((fit(h)-fit(-h))/(2*h),new,atol=1.e-10)
                np.testing.assert_allclose(old,-(a+b)*d)
                np.testing.assert_allclose(w.residual(d,y,d,False),y-2*d)
    with pytest.raises(ValueError):w.projectors(s*0,g,t)
    np.testing.assert_allclose(w.residual(t,0,0,False),-t)

def test_switch_and_motion():
    assert w.FLAGS['mix']==(1,1,1) and w.FLAGS['badmix']==(1,0,1)
    assert w.FLAGS['SN']==(0,1,1)
    a=np.array([[0,0],[3,2],[5,6],[9,10]])
    b=st.factorial(a)
    np.testing.assert_allclose(b[6]+b[7],b[5])
    np.testing.assert_allclose(b[4],[1,2])
    cap=runpy.run_path(str(base/'scripts/v221-submit.py'))['within']
    assert not cap(.8,0,0,.051,pilot=True)
    assert not cap(.8,.62,.04,.03)
    assert cap(.8,.62,.04,.03,final=True)
    assert not cap(.8,.79,0,.02,final=True)
    assert not st.gate(dict(test={},QSO21={},QSO22={}))['start']
    assert data('lock')['a']==data('pilot')['lock']['source']
    assert sum(x['v'] for x in data('lock')['roles'].values())==512680

def test_release_and_sign():
    cfg=runpy.run_path(str(base/'scripts/v221-manifest.py'))['build']()
    assert cfg==data('solution') and cfg['tracks']==34393 and cfg['visits']==986547
    for name in ['dev','eval']:
        q=data('proof_'+name)
        for k in ['J','T','SN','joint','badmix','old','oldstar']:
            assert max(q['prior'][k])<1.e-8
        for row in data(name)['records']:
            assert row['linear']<1e-6 and max(row['add'])<1.e-6
            for k,a in row['verify'].items():assert max(a[-3:])<1e-5
        for v in data('inject_'+name)['motion'].values():
            assert .98<=v['ci'][0][0]<=v['ci'][1][0]<=1.02
            assert v['static']<1e-7
    d=data('stats_eval')
    assert d['positions']['APO/r']['changed'][5:9]==[3290,3290,3290,0]
    assert all(t['bad'][:2]==[0,0] for t in data('numerical')['tests'].values())
    assert all(t['failed']==0 for t in data('inject_eval')['fd'].values())
    assert not data('choice')['eligible'] and data('choice')['candidate']=='T'
    assert data('lock')['aliases_dropped']==0
    assert data('ledger')['cpu']['charged']<=.45 and data('ledger')['open']==0
    assert sum(a['charged'] for a in data('ledger')['allocations'])==pytest.approx(data('ledger')['cpu']['charged'])

def test_aperture_and_motion():
    d=data('pair_eval')
    assert d['fixed21']['check']['fields']==7 and d['fixed22']['check']['fields']==15
    assert max(abs(np.array(d['fixed21']['check']['gap'])))<1e-9
    a=data('stats_eval')['cluster']['matched1']['diff']['mean']
    np.testing.assert_allclose([a[0][1],a[3][1]],[1.219,1.094],atol=.001)
    assert data('pilot')['lock']['n']==50298
    for k in ['inside','outside']:
        t=data('stats_'+k)['pm']
        assert data('J_'+k)['n']==sum(t[w]['n'] for w in ['held','QSO','GPS1+','HLC','ordinary'])
