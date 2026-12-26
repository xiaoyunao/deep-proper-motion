import json
import numpy as np
import pandas as pd
from deep_pm.stellar_metrics_v216 import weighted_quantile,run,NREP


def sample(n=370):
    rng=np.random.default_rng(216)
    g=pd.DataFrame(dict(sid=np.arange(n),sample='QSO',mode='joint_multi_epoch',origin=np.arange(n)%10,
             zone=3,early=np.arange(n)%11,late=np.arange(n)%14,r=rng.uniform(21,23,n),
             color=rng.normal(size=n),strict=True,indep=np.arange(n)%4==1))
    for i,m in enumerate('JLGAH'):
        for d in 'en':
            g[m+d]=rng.normal(loc=.1*i,scale=7-i/2,size=n)
            g[m+'s'+d]=6.
    return g


def test_quantile_frequency():
    gs=np.array([1,0,0,1,2,2])
    y=np.array([1,3,9,5,2,-7])
    w=np.array([[1,1,1],[3,0,0],[2,1,0],[1,0,2]])
    for q in [.5,.68,.95]:
        want=[np.quantile(np.repeat(y,r[gs]),q) for r in w]
        np.testing.assert_allclose(weighted_quantile(y,gs,w,q),want)


def test_scorecard():
    g=sample()
    g.loc[g.index[:4],'zone']=2
    g.loc[g.index[4:10],'mode']='nsc_only'
    t=run(g,'JLGAH','new3')
    q=t['metrics']['QSO_21']['multi']
    z=g.iloc[10:][g.iloc[10:].r<22]
    assert q['n']==len(z)
    assert t['metrics']['QSO_0']['nsc']['n']==6
    assert abs(q['paired']['GH'][1]-(abs(z.Hn.median())-abs(z.Gn.median())))<1e-12
    assert abs(q['shift']['GH'][1]-(z.Hn-z.Gn).median())<1e-12
    assert len(q['power']['GH']['worst'])==8
    assert len(q['bounds']['GH'])==8
    assert t['nrep']==NREP
    json.dumps(t,allow_nan=False)


def test_external_uncertainty():
    g=sample()
    g['sample']='HLC'
    g['error_e']=8.
    g['error_n']=8.
    g['early']=2
    g['Lse']=6.
    g['Je']=9.
    g['Le']=11.
    t=run(g,'JL','dev')
    s=t['metrics']['HLC_21']['multi']
    assert s['J']['c1'][0]==1 and s['L']['c1'][0]==0
    assert s['paired']['JL'][0]==2.
    assert 'ci_early' not in s and 'bounds' not in s
