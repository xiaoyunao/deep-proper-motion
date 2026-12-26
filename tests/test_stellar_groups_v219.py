import json
import numpy as np
import pandas as pd
import pytest

from deep_pm import stellar_groups_v219 as groups


def synthetic():
    rng = np.random.default_rng(1111)
    centers = np.repeat(np.arange(8), 160)
    n = len(centers)
    k = np.arange(n)
    data = pd.DataFrame(dict(origin=centers, early=centers, late=centers, sid=k,
                             physical_id=k, component=0, edge=.1,
                             ra=(centers*20.+rng.normal(0,.075,n))%360., dec=45.+rng.normal(0,.05,n),
                             r=21.3+((k//2)%2), span=14.,mode='joint_multi_epoch',
                             sample=np.where(k%2,'held','QSO'), collision=False))
    for m in 'JLT':
        data[m+'e'] = rng.normal(size=n)
        data[m+'n'] = rng.normal(size=n)
        common = rng.normal(size=(48,2))
        data[m+'draw'] = [common.ravel()]*n
        data[m+'cov'] = [(np.array([[2.,.1],[.1,1.]])+np.cov(common.T)).ravel()]*n
    return data


def test_group_p2_primary_and_angular_tensor():
    f = synthetic()
    f.loc[0,'collision'] = True
    f.loc[2,'mode'] = 'joint_dual'
    f.loc[3,'span'] = .8
    f.loc[4,'r'] = 23.
    a = groups.run('dev',f)
    json.dumps(a,allow_nan=False)
    q,h = groups._subsets(f)
    assert len(q) == 638 and len(h) == 639
    assert a['clean_pairs']['QQ']['objects'] == [637,637]
    x = groups.sp.prepare(q,'JLT')
    y = groups.sp.prepare(h,'JLT')
    r = groups.sp.pairs(x,y,False,217,midpoint=(0,1,2))
    np.testing.assert_allclose(a['pairs']['Qgal']['raw'][-1],r['raw'][-1])
    np.testing.assert_allclose(a['pairs']['Qgal']['centered'][-1],r['centered'][-1])
    for group in groups.GROUPS:
        np.testing.assert_allclose(a['pairs']['Qgal']['errors'][group]['midpoint']['ci'],
                                   r['errors'][group]['midpoint']['ci'])
    z = a['apertures']['Q21']['circle_0.210_10']
    assert z['cv_fields'] == z['fields'] == 8
    b = groups.run('extra', f.drop(columns=['Le','Ln','Lcov','Ldraw']),a)
    assert b['apertures']['Q21']['circle_0.210_10']['dev_n'] == 8


def test_common_and_segment_difference():
    f = synthetic().iloc[:40]
    shared = np.cov(f.Jdraw[0].reshape(48,2).T)
    ii = np.arange(len(f))
    y,v,d = groups._measure(f,'J',ii,np.full(40,.025))
    np.testing.assert_allclose(d[0].T@d[0]/47,shared)
    np.testing.assert_allclose(v[0],np.array([[2.,.1],[.1,1.]])/40.)
    y,v,d = groups._measure(f,'J',ii,np.repeat([-.05,.05],20))
    np.testing.assert_allclose(d,0.,atol=1e-12)
    np.testing.assert_allclose(v[0],np.array([[2.,.1],[.1,1.]])/10.)
    f['Jcov'] = [np.zeros(4)]*40
    with pytest.raises(ValueError,match='exceeds'):
        groups._measure(f,'J',ii,np.full(40,.025))


def test_cluster_matches_control():
    f = synthetic().iloc[:160].copy()
    f['faint'] = f.sid%2==0
    f['stratum'] = f.sid//2 % 8
    f['on'] = f.sid<128
    a = groups._cluster_moments(f,'matched')
    b = groups.ngc.contrasts(f,'JLT','matched')
    for i,m in enumerate('JLT'):
        np.testing.assert_allclose(a['delta']['mean'][i],b[m]['delta']['mean'])
    np.testing.assert_allclose(a['stratum']['delta']['change_ci'],b['stratum']['norm_change'])
    assert 'delta' not in a['early']


def test_legacy_order_and_parallel_transport():
    f = synthetic()
    t = f[f.r<22]
    b = groups.ngc._qso(t,'JLT',groups.REFSPAN)['21_0.210_10']
    a = groups._apertures(t,'JLT',{},False,True)['circle_0.210_10']
    np.testing.assert_allclose(a['rms'],[b[m]['rms'] for m in 'JLT'])
    np.testing.assert_allclose(a['conditional'],[b[m]['prediction'] for m in 'JLT'])
    center = groups.ngc.unit([0],[45])[0]
    _,rot = groups._geometry(t,center)
    np.testing.assert_allclose(rot@rot.transpose(0,2,1),np.tile(np.eye(2),(len(t),1,1)),atol=1e-12)


def test_field_jackknife_whole_membership():
    # A shared scan touches two apertures. The leave-scan statistic must
    # remove both footprints, including repeated members of the first.
    motion = np.zeros((6,2,2))
    motion[:,0,0] = np.arange(1,7)
    motion[:,1,1] = .5*motion[:,0,0]
    obs = [dict(origin={n},late={1},early={0,n+1} if n in (0,1) else {n+1})
           for n in range(6)]
    res = groups._field_jackknife(motion,obs)
    assert res['late']['groups']==1 and 'ci' not in res['late']
    assert res['early']['max_fraction']==2/6
    center = np.sqrt((motion**2).sum(-1).mean(0))
    expected = np.array([np.sqrt((motion[[i for i in range(6) if k not in obs[i]['early']]]**2)
                                  .sum(-1).mean(0)) for k in range(7)])
    np.testing.assert_allclose(res['early']['influence'],abs(expected-center).max(axis=0))
    np.testing.assert_allclose(res['early']['delta'],groups._jackknife(
        center-center[0],expected-expected[:,[0]]))


def test_spherical_basis_sign_near_wrap():
    g = pd.DataFrame({'ra':[359.97,.01], 'dec':[89.8,89.8]})
    c = groups.ngc.unit([0.],[89.8])[0]
    _,R = groups._geometry(g,c)
    # East at the point of larger RA turns slightly north relative to
    # the common center in the northern hemisphere.
    assert R[0,1,0] < 0 < R[1,1,0]
    expected = np.deg2rad(.01)*np.sin(np.deg2rad(89.8))
    assert abs(R[1,1,0]-expected)<1e-9
