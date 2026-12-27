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
