"""Only tiny synthetic, binned inputs for the anonymous figure reader."""
import json
import numpy as np
import pytest

from deep_pm.stellar_plots_v217 import angular_data, qso_data, render


def sky():
    n = [100, 70, 200, 49, 50, 619]
    p = np.repeat([[1., .3, .7]], len(n), axis=0)
    ci = np.stack([p[:-1]-.2, p[:-1]+.2], axis=2)
    bins = dict(ci=ci.tolist(), delta=(ci-1).tolist(), groups=[10,4,7,12,5])
    z = dict(possible=5000, n=n, raw=p.tolist(), errors={'origin': {'bins': bins}})
    return dict(stage='dev', methods=list('JLT'), edges=[0,.05,.1,.25,.5,1],
                primary=[.05,.5], pairs={'QQ':z, 'Qgal':{'possible':0}})


def metrics():
    trends = [dict(r=20.125+.25*i, n=21, pct=np.broadcast_to(
        np.array([-2., .1, 2.])[:,None,None], (3,3,2)).tolist(), p68=[4.,2.,3.])
        for i in [0,1,3,4]]
    h = np.zeros((3,2,70,80), int)
    h[:,:,1,40] = 16
    z = dict(n=84, x=np.linspace(20,23.5,71).tolist(), y=np.linspace(-24,24,81).tolist(),
             h=h.tolist(), trend=trends)
    return dict(stage='dev', modes='JLT', density={'QSO':z})


def test_exclude_pooled_bin_and_break_pair_support_gaps():
    q = sky()
    x, panels = angular_data(q)
    raw, _, d, _, mask = panels['QQ']
    assert len(x)==5 and x[0]==.025 and list(panels)==['QQ']
    assert mask.tolist()==[True,False,True,False,True]
    assert np.isnan(raw[~mask]).all() and np.isnan(d[~mask]).all()
    np.testing.assert_allclose(d[0],[0,-.7,-.3])
    q['methods'] = list('LJT')
    with pytest.raises(ValueError):
        angular_data(q)


def test_magnitude_uses_two_dimensional_quantile_with_overflow():
    q = metrics()
    _, n, h, pct, p68 = qso_data(q)
    assert n.sum()==84 and h[0].sum()==16
    assert np.isnan(p68[2]).all() and np.isnan(pct[2]).all()
    np.testing.assert_allclose(p68[0], [4.,2.,3.])
    del q['density']['QSO']['trend'][1]['p68']
    with pytest.raises(ValueError):
        qso_data(q)


def test_output_and_manifest(tmp_path):
    for key, report in [('spatial',sky()),('metrics',metrics())]:
        (tmp_path/f'v217_{key}_dev.json').write_text(json.dumps(report))
    render('dev',tmp_path,tmp_path)
    m=json.loads((tmp_path/'plots_dev.json').read_text())
    assert m['03_qso']['denominator']==84
    assert m['02_angular']['masks']['QQ']['groups']==[10,4,7,12,5]
    for stem in ['02_angular','03_qso']:
        assert (tmp_path/f'{stem}_dev.pdf').read_bytes().startswith(b'%PDF')
        assert (tmp_path/f'{stem}_dev.png').read_bytes().startswith(b'\x89PNG')
