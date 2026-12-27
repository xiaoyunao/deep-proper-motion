from pathlib import Path
import runpy

import numpy as np
import pandas as pd
import pytest
from deep_pm import stellar_work_v220 as work, stellar_stats_v220 as stats
from deep_pm.unified_model_v212 import design

def test_frozen():
    t=pd.DataFrame(dict(physical_id=['star','qso'],detection_id=['x','y']))
    assert work.sign(t)==work.sign(t.iloc[::-1])
    for k in t:
        z=t.copy()
        z[k]=z[k].iloc[0]
        assert work.sign(z)!=work.sign(t)
    assert work.sign(t)!=work.sign(t.assign(detection_id=['y','x']))

def test_dcr():
    g=pd.DataFrame(dict(kind=['DECam/g']*3,pointlike=[True,False,True],chrom=True,geom=[True,True,False],ze=.6,zn=.8,dc=.5))
    d=design(g,[['DECam/g','dcr','point']])@[-30.]
    np.testing.assert_allclose(-d,[[9,12],[0,0],[0,0]])

def test_gauge():
    t=np.array([0,0,10,10.])
    H=np.einsum('i,ab->aib',[-.05,-.05,.05,.05],np.eye(2))
    assert max(work.gauge(H,t/10,t))<1e-12
    assert work.gauge(H,t/10,np.array([0,1,9,11]))[1]>0

def test_relative_and_injection():
    t=np.arange(9.)-4
    G=np.eye(9)-np.ones((9,9))/9
    S=G-np.outer(t,t)/(t@t)
    P,F,cond=work.projectors(S,G,t)
    assert abs(cond-1)<1e-9
    R=np.eye(9)-F@G
    for x in (t,5*np.sin(t),-5*t):
        np.testing.assert_allclose(R@P@S@x+F@G@x,x-x.mean(),atol=1.e-12)
    with pytest.raises(ValueError):
        work.projectors(S*0,G,t)
    with pytest.raises(ValueError):
        work.projectors(S,G,t*0)

def test_j_and_no_duplicate():
    g=pd.DataFrame(dict(kind=['DECam/g'],pointlike=True,chrom=True,geom=True,ze=1.,zn=0.,dc=1.,dm=0.,magok=True))
    x=design(g,[['DECam/g','dcr','point'],['DECam/g','dcr','galaxy']])
    j=np.array([[20.,7.]])-x@[-37.878,-30.]
    np.testing.assert_allclose(j,[[57.878,7.]])
    assert len(set(stats.C))==len(stats.C)==24
    a=np.zeros((24,1))
    for k,v in [('00',3),('S',4),('N',6),('SN',7)]:a[stats.C.index(k)]=v
    np.testing.assert_allclose(stats.factorial(a).ravel(),[1,3,1,3,0])

def test_common_draws_guard():
    d=work.kernels.phot_noise([7,7,8],'gi')
    np.testing.assert_array_equal(d[0],d[1])
    assert not np.allclose(d[1],d[2])
    ok=runpy.run_path(str(Path(__file__).parents[1]/'scripts/v220-submit.py'))['within']
    assert not ok(.8,0,0,.051,pilot=True)
    assert not ok(.8,.6,.05,.05)
    assert ok(.8,.6,.05,.05,final=True)
    assert not ok(.8,.79,.02,0,final=True)

def test_actual_closure():
    import json
    root=Path(__file__).parents[1]/'results/summary'
    def read(k):return json.loads((root/('v220_'+k+'.json')).read_text())
    lock=read('lock')
    assert lock['release']=='83bcffaa47fc3a3d709cdef079d667d6f3b52e6932fe8413bec2f8b23810758b'
    assert sum(q['n'] for q in lock['roles'].values())==lock['n']
    for split in ['dev','eval']:
        record=read(split)
        d=read('results_'+split)
        assert d['order']==stats.C and record['jerror']<1.e-5
        assert sum(x['n'] for x in d['archive'].values())==record['n']
        for x in d['archive'].values():
            assert max(x[k] for k in ('pm','jpm','cov','jcov'))<1.e-8
        for name,v in d['flow'].items():
            role=lock['roles'][split+'/'+name]
            assert (role['n'],role['v'])==(v['n'],v['visits'])
        for k in ['QSO/21','QSO/22']:
            a=np.array(d['pm'][k]['estimate'])
            np.testing.assert_allclose(a[0,:10],a[stats.C.index('SN'),:10])
    for v in read('extra_eval')['injection'].values():
        lo,hi=v['recovered']['ci']
        assert .98<lo<=hi<1.02 and v['offset_after']<1.e-5
    ledger=read('ledger')
    assert ledger['open']==0 and ledger['cpu']['charged']<.45 and ledger['gpu']['charged']==0
    assert sum(a['charged'] for a in ledger['allocations'])==pytest.approx(ledger['cpu']['charged'])
