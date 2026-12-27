"""P0 orientation, grouping, paired sensitivity, and balancing contracts."""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

from deep_pm import selection_v224 as s


def test_selection_common_cells_public_anchor():
    root=Path(__file__).parents[1]
    path=root/'scripts/v224-selection-cells.py'
    spec=importlib.util.spec_from_file_location('cell_script',path)
    cells=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cells)
    q,g=[s.read_summary(root/f'results/summary/v223_quality_{k}.json')['data'] for k in ('qso','held')]
    out=cells.contrast(q['confirmations'],g['all'],10)
    assert out['counts'].tolist()==[28284,21441,989970,23859]
    assert out['cells']==len(s.public_cells([q,g]))==611
    assert out['delete'][8]['groups']==182
    np.testing.assert_allclose(out['value'][4:6],[.238141,.766618],atol=1e-6)
    np.testing.assert_allclose(out['delete'][8]['se'][4:6],[.111826,.117159],atol=1e-6)
    np.testing.assert_allclose(out['value'][-5:],[3.424,3.412,2.879,3.228,4.028],atol=.00051)


def test_selection_disjoint_not_required():
    # B is a subset of A here. Remove the same run in both.
    x=np.arange(100)
    g=pd.DataFrame(dict(sky16=x%11,run=x%18,night=x%21,pm_e=x,pm_n=x[::-1]**2))
    b=g.iloc[::6]
    a=s.jk(b,g)
    assert 'envelope' not in a   # only three early scans in B
    r=[]
    for k in range(11):
        d=s.q.state(g[g.sky16!=k])
        e=s.q.state(b[b.sky16!=k])
        r.append(np.median(e,0)-np.median(d,0))
    np.testing.assert_allclose(a['sky16']['ci'],s.q.bounds(a['value'],np.stack(r)),equal_nan=True)
    g['early']=[[k%16,k%21] for k in x]
    z=s.deletes(g,'early')
    assert z['links']==sum(len(set(k)) for k in g.early)
    assert z['groups']==21


def test_selection_match_no_motion_no_unshared_strata():
    g=pd.DataFrame({'sky32':[1,2,1,1,1,2,2], 'which':[0,0,1,1,1,0,0],
                    'draw':np.uint64(2**63)+np.array([1,2,5,4,6,7,8],dtype=np.uint64)})
    out=s.equal_support(g,['sky32'],[0,1])
    assert out.index.tolist()==[0,3]
    assert not len(s.equal_support(g,['sky32'],[0,1,2,3]))


def test_selection_withdraw_and_prefix_order():
    x=np.arange(64)
    g=pd.DataFrame(dict(sky16=x%11,run=x%18,night=x%21,pm_e=x,pm_n=x[::-1]**2,
                        passes=np.repeat([127,125,121,123],16)))
    g['high_quality']=g.passes.eq(127)
    a=s.stages(g)
    assert a['prefix'][1]['passed']['n']==32
    assert a['prefix'][2]['failed']['n']==16
    assert a['withdraw'][1]['failed']['n']==16
    assert a['withdraw'][2]['failed']['n']==16
    np.testing.assert_allclose(a['full_minus_all']['value'],[-24,24*(2*(63-7.5)-24)])



def test_historical_selection_requires_stellar_score_in_index():
    """Schema regression: tiny fixtures must reach the *count* guard with every SMD column."""
    import duckdb
    import pytest
    n=48
    k=np.arange(n)
    rows=pd.DataFrame(dict(ra_deg=1.,dec_deg=1.,r=21.+k%2,draw=k,pm_e=k,pm_n=-k,passes=127,
                      spec=k<24,high_quality=True,confirmed=k<24,held=k>=24,star=.90,pointlike=True,
                      k=1,obs_gi=1.,span_years=18.,sdss_runs=2,mode='joint_multi_epoch',
                      scan_zone=3,status='finite'))
    with duckdb.connect() as db:
        db.register('idx',rows)
        db.register('frozen',rows.drop(columns='star'))
        cell=s.hp.ang2pix(32,1.,1.,lonlat=True)
        with pytest.raises(AssertionError,match='Arrays are not equal'):
            s.historical(db,[cell])


def test_selection_signed_aggregates_and_sequential_flow():
    root=Path(__file__).parents[1]
    d=root/'results/summary'
    x=s.read_summary(d/'v224_selection.json')
    old=s.read_summary(d/'v223_quality_qso.json')['data']
    held=s.read_summary(d/'v223_quality_held.json')['data']
    plan=s.read_summary(d/'v224_roles.json')
    assert x['source']==s.digest(Path(s.__file__))
    assert x['inputs']['quality_code']==s.digest(Path(s.q.__file__))
    assert x['inputs']['frozen']==s.read_summary(d/'v223_quality_join.json')['sha']
    assert [x['inputs'][k] for k in ('idx','roster')]==plan['hashes'][:2]
    r=x['results']
    for mag in s.BIN:
        s.validate(r['galaxies'][mag]['main'],held['all'][mag])
        for label,prior in [('all','all'),('confirmation','confirmations')]:
            b=r[label]['bins']
            a=old[prior][mag]
            s.validate(b['main'][mag],a)
            s.validate(b['recommended'][mag],a['layers']['high_quality'])
    for mag in ('21','22'):
        h=r['confirmation']['bins']
        stages=h['flow'][mag]['stages']
        base=h['main'][mag]['n']
        for t in stages['prefix']:
            assert t['base']==base and t['passed']['n']+t['failed']['n']==base
            base=t['passed']['n']
        assert all(t['passed']['n']==base==h['recommended'][mag]['n'] for t in stages['withdraw'])
    r0=r['historical_cells']['raw']['ge10']
    a=s.read_summary(d/'v224_cells.json')['confirmations']['10']
    assert r0['cells']==a['cells'] and r0['counts']==a['counts']
    np.testing.assert_allclose(r0['value'],a['value'][4:6],atol=1e-8)
    np.testing.assert_allclose(r0['rms'],[a['value'][j] for j in (10,12,13,14)],atol=1e-8)
    b=r['matching']['both']
    for name,z in b.items():
        if name=='seen':continue
        for k in ('1','10'):
            v=z['ge'+k]
            pre=z['before_'+k]['ge'+k]
            assert pre['cells']==v['cells'] and len(set(v['counts']))==1
    assert r['members']['repeated']==0 and r['members']['missing_nights']==0
