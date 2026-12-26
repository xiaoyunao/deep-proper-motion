import json
import numpy as np
import pandas as pd
import pytest
from scipy.stats import t
from deep_pm.stellar_scores_v217 import run
from deep_pm.stellar_spatial_v216 import prepare,pairs


def sample():
    i=np.arange(190)
    rng=np.random.default_rng(217)
    g=pd.DataFrame(dict(sid=i,physical_id=i+100,mode='joint_multi_epoch',joint=True,span=9.,
        strict=True,sample=np.where(i<100,'QSO','held'),zone=3,indep=False,
        ra=rng.uniform(-.3,.3,len(i))%360,dec=rng.uniform(-.1,.1,len(i)),
        r=21.04+np.zeros(len(i)),origin=i%8,early=i%7,late=i%11))
    for c in 'en':
        y=rng.normal(2,1,len(i))
        for m,x in zip('JLT',[1.,.5,.7]):
            g[m+c]=x*y
            g[m+'s'+c]=2.
    return g


def test_midpoint_on_same_pairs_and_bootstrap():
    f=sample()
    f.loc[0,'Tse']=np.nan
    a,b=run(f,'fixture')
    json.dumps([a,b],allow_nan=False)
    assert a['pairs']==['JL','JT','LT']
    q=a['metrics']['QSO_21']['multi']
    assert q['n']==100 and q['n_error']==99
    assert a['coverage_input']['QSO']['common']==99
    np.testing.assert_allclose(q['ci_origin']['JT'][0][2],-30.)
    np.testing.assert_allclose(q['ci_late']['LT'][1][2],40.)
    np.testing.assert_allclose(a['density']['QSO']['trend'][0]['p68'],[q[m]['p68'] for m in 'JLT'])
    x=b['pairs']['Qgal']
    data=x['errors']['origin']
    j,l,r=x['raw'][-1]
    np.testing.assert_allclose(np.mean(data['main']['delta'][2]),r-j)
    np.testing.assert_allclose(np.mean(data['vs_L']['delta'][2]),r-l)
    target=r-(j+l)/2
    draws=[]
    for k in range(8):
        x,y=[prepare(f[(f.origin!=k)&f['sample'].eq(z)],'JLT') for z in ('QSO','held')]
        a,b,c=pairs(x,y,False,216)['raw'][-1]
        draws.append(c-(a+b)/2)
    width=t.ppf(.975,7)*np.sqrt(7)*np.std(draws)
    np.testing.assert_allclose(data['midpoint']['estimate'],target)
    np.testing.assert_allclose(data['midpoint']['ci'],[target-width,target+width])


@pytest.mark.parametrize('column,value',[('strict',False),('physical_id',101),('sid',1),('Te',np.nan),
                                         ('joint',False),('sample','cluster')])
def test_no_silent_removal(column,value):
    f=sample()
    f.loc[0,column]=value
    with pytest.raises(ValueError):run(f,'fixture')
