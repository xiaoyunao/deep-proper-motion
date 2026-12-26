import json
from types import SimpleNamespace
import numpy as np
import pandas as pd
from deep_pm.stellar_variance_v216 import (variance,train,summarize,_clusters,
                                          _covers,TERMS)

def one(sample='test',model=None):
    t=np.arange(6.)
    j=np.tile(np.eye(2),(len(t),1,1))
    h=(t-t.mean())/np.sum((t-t.mean())**2)
    H=np.einsum('n,ij->inj',h,np.eye(2))
    d=np.random.default_rng(216).normal(size=(6,48,2))
    G=dict(kind=['APO/r']+['DECam/g']*5,sigma_east_mas=np.repeat(20.,6),
           sigma_north_mas=np.repeat(30.,6),night=[1,1,2,3,4,5],sid=[36],sample=[sample])
    f=SimpleNamespace(residual=np.column_stack((t+1,t*2)),weight=np.ones(6))
    return variance(G,t,f,H,j,d,-d,j,None,model)

def test_fixed_members():
    x=one()
    np.testing.assert_allclose(x['noise'][2:4],0,atol=1e-10)
    np.testing.assert_allclose(x['draw'],0,atol=1e-10)
    p=x['components'].reshape(len(TERMS),3)
    assert p[5,0]<0 and p[0,0]>0
    np.testing.assert_allclose(p.sum(0),x['cov'][[0,1,3]])
    np.testing.assert_allclose(x['cov'],[2900/17.5,0,0,3400/17.5])
    np.testing.assert_allclose(one(model={'floor_mas':22.})['altcov'],
                               [(400+22**2)/17.5,0,0,(900+22**2)/17.5])

def test_shared_mean():
    d=np.random.default_rng(2).normal(size=(48,2))
    d-=d.mean(0)
    c=np.cov(d.T)
    u=_clusters(np.ones((30,2)),np.broadcast_to(c+np.eye(2),(30,2,2)),
                np.broadcast_to(d,(30,48,2)),np.ones(30))
    np.testing.assert_allclose(u['total'],c+np.eye(2)/30)

def test_full():
    x=one()
    rows=[]
    for i in range(260):
        row=dict(sid=i,origin=i%10,early=i%5,late=i%7,r=21.5,mode='joint_multi_epoch',
                 zone=3,sample='test' if i<210 else 'HLC',jsee=2.,jsen=3.,error_e=2.,error_n=3.)
        for mode in 'JL':
            row.update({mode+k:v for k,v in dict(x,e=.1,n=1).items()})
        rows.append(row)
    g=pd.DataFrame(rows)
    assert train(g)['n']==210
    for stage in ('dev','new'):
        a=summarize(g,'JL',stage)
        json.dumps(a,allow_nan=False)
        assert a['samples']['HLC']['bins']['all']['J']['shared05_n']==50

def test_ellipse():
    from scipy.stats import chi2
    c=np.broadcast_to(np.array([[2.,1.],[1.,2.]]),(2,2,2))
    y=np.array([[2.,2.],[2.,-2.]])
    a,hits=_covers(y,c)
    expected=np.einsum('ni,nij,nj->n',y,np.linalg.inv(c),y)
    np.testing.assert_array_equal(hits[:,4],expected<=chi2.ppf(.6827,2))
    np.testing.assert_allclose(a['mahal'][0],np.median(np.sqrt(expected)))
