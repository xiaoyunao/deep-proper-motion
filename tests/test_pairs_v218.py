"""Analytic matched-position experiments, no survey input."""
import json
import numpy as np
import pandas as pd
import pytest

from deep_pm.stellar_pairs_v218 import run, _draw_pairs


def visits(origin=0, multiplier=1., sdss=False):
    v = []
    signs = np.tile([-1.,1.],24)*np.sqrt(47/48)
    for sid,ra in enumerate([359.935,.065]):
        for k,amp in enumerate([3.,1.,-1.,-3.]):
            x = amp*multiplier
            draws = np.stack([signs*x+11, np.full(48,-13.)],axis=1).ravel()
            v.append(dict(sid=origin*2+sid,ra_deg=ra+k*1e-5,dec_deg=0.,origin=origin,x=x,y=0.,
                          group=f'SDSS:{k//2}:{k%2}' if sdss else f'NSC:{k}',
                          night=k//2,kind='APO/r' if sdss else 'DECam/i',common=draws))
    return pd.DataFrame(v)


def test_same_pairs_exact_controls_and_synchronous_dot():
    f=visits()
    report=run(pd.concat([f,f.iloc[:1]]).sample(frac=1.,random_state=5))
    json.dumps(report,allow_nan=False)
    assert report['by_kind']['DECam/i']['aliases']==1
    for k,a,b in [('nsc_exposure_night',5,-4),('nsc_exposure_same_night',5,3),('nsc_night',3,-4)]:
        out=report['comparisons'][k]['primary']
        assert out['pair_filters']==1 and out['anchors']==8
        np.testing.assert_allclose(out['mean'],[a,b,a,b,a-b,a-b,0.],atol=1e-12)
        assert 'median_ci' not in out
    q=run(visits(sdss=True))['comparisons']['sdss_group_run']['primary']
    # Other camcols of the same run are neither same-group nor distinct-run controls.
    np.testing.assert_allclose(q['mean'],[5,-4,5,-4,9,9,0.],atol=1e-12)


def test_must_observe_the_same_other_star_at_both_epochs():
    f=visits()
    for cut in (f.iloc[:4],f[f.night==0],f.assign(kind=np.where(f.night,'DECam/g','DECam/r'))):
        q=run(cut)['comparisons']['nsc_exposure_night']['primary']
        assert not q['pair_filters'] and not q['origins']
    with pytest.raises(ValueError,match='physical identity'):
        run(f.assign(physical_id=2))
    f.loc[2,'night']=42
    with pytest.raises(ValueError,match='inconsistent night'):
        run(f)


def test_robust_blocks_subsampling_and_determinism():
    f=pd.concat([visits(i,multiplier=i+1) for i in range(5)])
    q=run(f)['comparisons']['nsc_exposure_night']['primary']
    assert q['origins']==5
    assert q['median'][4]==pytest.approx(9*9)
    assert q['mean'][4]==pytest.approx(11*9)
    assert q['median_ci'][4][0] <= q['median'][4] <= q['median_ci'][4][1]
    for n in [2,100,5000]:
        i,j=_draw_pairs(n,200,np.random.default_rng(0))
        assert np.all((0<=j)&(j<i)&(i<n))
        assert len(np.unique(i*n+j))==min(n*(n-1)//2,200)
