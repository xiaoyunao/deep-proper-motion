"""P0 public and synthetic checks. No direct validation data."""
import json
import runpy
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from deep_pm.release_p0_v219 import audit_cov, cmd, funnel, key, VAR


def test_full_signed_catalogue_and_fixed_paired_denominators():
    mod = runpy.run_path('scripts/v219-p0.py')
    x = mod['audit']()
    assert x['parent'] == sum(x['status'].values())
    assert x['main_modes']['joint_multi_epoch'] - x['previous_main']['joint_multi_epoch'] == 12
    assert x['main_modes']['joint_two_epoch'] - x['previous_main']['joint_two_epoch'] == 6
    assert x['parent_unknown_r'] == 350051195
    assert x['finite']['unknown_r'] == 93689487
    assert x['outside_registered'] == 5659055
    assert x['probes']['ordinary']['rows']==221500
    assert x['probes']['ordinary']['steps'][-1]['n']==19525
    assert x['probes']['motion']['steps'][-1]['n']==4208
    assert x['confirmation']['locked_spectroscopic_r']['21']['n']==45860
    assert sum(x['main_modes'].values()) == x['main']['n']
    q = {r['comparison']:r for r in x['paired'] if r['mode']=='joint_multi_epoch' and r['mag']==21}
    assert q['nsc']['ours']['n'] == 876488
    assert q['xiao']['ours']['n'] == 840852
    assert q['xiao']['gain_C0_pct'] < q['xiao']['gain_external_pct']
    assert x['motion']['opportunities']['native_fit'] == 270064
    assert json.loads(Path('results/summary/v219_p0_audit.json').read_text())['paired'] == x['paired']


def test_state_order_and_signed_cross_term():
    c = np.diag([40.,4.,50.,9.])
    c[1,3] = c[3,1] = -1.
    f = pd.DataFrame({k:[[0.,0.]] for k in VAR})
    f['sdss_var'] = [[5.,10.]]
    f['reference_coefficient_cross'] = [[-1.,-1.]]
    f['cov4'] = [c.ravel()]
    sd,n = audit_cov(f)
    assert n == 1
    np.testing.assert_allclose(sd, [[2.,3.]])
    c[3,1] = 0.
    with pytest.raises(ValueError, match='asymmetric'):
        audit_cov(f)
    assert key(['b','a']) == key(['a','b']) != key(['ab'])


def test_loss_order_and_membership_gate():
    f = pd.DataFrame(dict(scan_zone=[3,1,3,3,3,3,3,3,3], mode=['joint_multi_epoch']*9,
                          r=[22.,20.,np.nan,22.,22.,22.,22.,22.,22.],
                          sdss_native_types=[[6],[6],[6],[3,6],[6],[6],[6],[6],[6]],
                          median_nsc_class_star=[.8]*9,has_neighbour_competition=np.arange(9)==4,
                          reference_used=np.arange(9)==5,span_years=[10.]*6+[9.9,10.,10.]))
    sd=np.ones((9,2))*10.
    sd[7,1]=10.1
    assert list(funnel(f,sd).values()) == [8,7,6,5,4,3,2]


def test_colour_cell_is_trained_only_on_even_hash_and_no_pm_data():
    f=pd.DataFrame(dict(physical_id=['10','11','13','15','17','19'],
                        radius=[.10,.10,.41,.10,.10,.10],colour_support=True,
                        obs_gi=[.51,.52,.50,1.4,1.5,1.57],r=20.,scan_zone=3,
                        sdss_runs=1,mode='joint_two_epoch'))
    q=cmd(f)
    assert q[0]['cells'][0]['colour_min']==.4
    assert q[0]['on']['test']==1 and q[0]['off']['test']==1
    assert not q[0]['counts_pass'] and q[1]['poisson_proxy'] is None


def test_bounded_origin_probe_resolves_members_and_misses(tmp_path):
    from deep_pm.release_p0_v219 import inspect
    from deep_pm.io import save_json, digest
    ordpath=tmp_path/'v2.7/main-production/origins/a.parquet'
    owner=tmp_path/'v2.12/production/owners/a.parquet'
    delta=tmp_path/'v2.12/production/delta/a.parquet'
    for p in (ordpath, owner, delta):
        p.parent.mkdir(parents=True)
    a, b=key(['x','y']),key(['z'])
    pd.DataFrame(dict(physical_id=[a,b],origin='a',owner=['b',None],status=['finite','insufficient_time_rank'],
        mode=['joint_multi_epoch','position_only'],r=[22.,None],mag_status=['available','unknown'],
        ra_deg=[.4,359.8],dec_deg=.2,reference_epoch=[2015.5,2010.],span_years=[11.,0.],sdss_runs=[1,0],
        median_nsc_class_star=[.9,None],sdss_native_types=[[6],[]],has_neighbour_competition=False,
        ids=[['x','y'],['z']],fit_ids=[['x','y'],['z']],groups=[['h','j'],['j']],fit_member_sha=[a,b]
    )).to_parquet(ordpath,index=False)
    save_json(ordpath.with_suffix('.json'),{ordpath.name:digest(ordpath)})
    pd.DataFrame(dict(physical_id=[a,b],reference_used=False,holdout_reference=False)).to_parquet(owner,index=False)
    v={k:[[1.,1.]] for k in VAR}
    pd.DataFrame(dict(physical_id=[a],scan_zone=3,component=1,reference_used=False,holdout_reference=False,
         pointlike=True,ra_deg=.4,dec_deg=.2,cov4=[(np.eye(4)*7).ravel()],n_core=1,n_k=1,n_l=1,n_m=1,**v)
         ).to_parquet(delta,index=False)
    save_json(delta.with_suffix('.json'),dict(n=1,parent=digest(ordpath)))
    out, ids, visits=inspect(tmp_path,'a',dict(origins={'a':[2,digest(owner)]}),{'a.parquet':digest(delta)},
                              {'a':dict(ra=[359.,360.],dec=[0,1]),'b':dict(ra=[0.,1.],dec=[0,1])})
    assert out['flow']['error10_both']==1 and out['transferred']==1 and out['missing_r']==1
    assert out['outside_nominal_parent_owner']==0 and set(ids)=={a,b} and len(visits)==3
