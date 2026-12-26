"""Synthetic Gaia position controls for the fixed T error experiment."""
import json
import numpy as np
import pandas as pd
import pytest
from deep_pm import stellar_floor_v218 as floor


def visits(n=500):
    rng=np.random.default_rng(12)
    rows=[]
    for sid in range(n):
        common = rng.normal(0.,2.,(48,2))
        coeff = np.zeros((2,7))
        coeff[0,0]=coeff[1,1]=3.
        for night in ('APO:1','DECam:1','DECam:2'):
            sd=night.startswith('APO')
            shared=rng.normal(0.,0. if sd else 30.,2)
            for j in range(1 if sd else 2):
                noise=np.hypot(10.,21. if sd else 15.)
                x,y=rng.normal(0.,noise,2)+shared
                rows.append(dict(sid=sid,origin=str(sid%8),group=night+str(j),night=night,
                                 kind='APO/r' if sd else 'DECam/g',pointlike=True,raw_e=10.,
                                 raw_n=10.,x=x,y=y,common=common.ravel(),gradient=coeff.ravel()))
    return pd.DataFrame(rows)


def test_scales_and_transfer():
    df=visits()
    report=floor.train(df)
    json.dumps(report,allow_nan=False)
    assert 15<report['sdss']<27 and 28<report['nsc']<42 and 23<report['eta']<39
    same=report['diagnostics']['same']
    assert same['n']==500 and 10<same['estimate']<20
    np.testing.assert_allclose(same['variance_medians'],[[200.,200.],[0.,0.],[0.,0.]])
    assert abs(same['N']['pooled_width']-1)<1e-6
    assert report['bootstrap']['other_minus_same']['ci95'][0]>0
    assert report['same_stars']['n']==500
    assert report==floor.train(df.sample(frac=1.,random_state=5))
    transfer=floor.train(df[:400],fixed=report)
    assert transfer['eta']==0. and transfer['used']==report['used']
    assert transfer['diagnostics']['same']['N']['floor']==pytest.approx(same['estimate'])


def test_site_and_physical_identity():
    a = visits(3)
    # Identical exposure is never a pair. Date without same site does not count either.
    a = a[a.night.ne('DECam:2')].copy()
    a.loc[a.group.eq('DECam:11'),'kind']='90Prime/g'
    a = pd.concat([a,a])
    a['pointlike']=a.sid.ne(2)
    r=floor.train(a)
    assert r['stars']==2 and r['duplicates']==6
    assert r['diagnostics']['same']['n']==r['diagnostics']['other']['n']==0
    assert r['eta']==0. and not r['shared_supported']
    assert floor.train(a.iloc[:0])['eta']==0.


def test_floor_targets_even_pooled_median():
    y=np.array([[20.,32.],[13.,91.]])
    v=np.array([[1.,8.],[5.,2.]])
    s=floor._floor(y,v,2)
    assert np.median(abs(y)/np.sqrt(v+2*s*s))==pytest.approx(floor.MEDIAN)
    assert floor._floor(y*0,v,1)==0.
