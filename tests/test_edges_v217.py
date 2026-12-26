"""Bounded developer field tests, independent of NERSC products."""
import numpy as np
import pandas as pd

from deep_pm import stellar_edges_v217 as edge


def test_sample_order_and_support():
    r = edge.ranks(66)
    assert r[:4]==[0,22,43,65] and len(set(r))==12
    m = dict(n='f',k=1,center=[0,0])
    ref = pd.DataFrame(dict(sid=np.repeat(np.arange(5),2),group=['a','b']*5,
                            origin='f',component=1,ra_deg=359.97,dec_deg=.0))
    original = ref.iloc[:4].copy()
    original.loc[3,'group'] = 'absent'
    n,s = edge.legacy_ids(m,ref,original)
    assert n==2 and s.sid.tolist()==[0] and s.overlap.all()
    # Losing one common reference takes the group below the frozen peel threshold.
    assert edge.legacy_ids(m,ref.iloc[2:],original)[1].empty


def test_shifted_support_wrap_and_grid():
    ref = pd.DataFrame(dict(sid=np.arange(5),group='a',ra_deg=[359.98,.50,359.59,.85,.99],dec_deg=0.))
    def surface(g,v,shift=0):
        return np.full((len(v),2),len(g)+shift)
    out,n = edge.truncate(dict(center=(0.,0.)),ref,ref.iloc[:2],surface)
    assert [n[k]['entries'] for k in ['core','shift','buffer','cutcore','cutshift','cutbuffer']]==[4,5,5,2,2,3]
    np.testing.assert_allclose(out['grid']-out['core'],.05)


def test_motion_subtract_and_rim_contrast():
    times = np.array([2002.,2010.,2014.,2017.,2018.])-2015.5
    d = pd.DataFrame(dict(sid=1,observation_time=51544.5+365.25*(times+15.5),
                          edge=.05,overlap=True,a0=1.,a1=0.,a2=0.,a3=1.,
                          sigma_east_mas=50,sigma_north_mas=60,
                          je=3.,jn=-2.,jx=3*times,jy=-2*times))
    row = edge.tracks(d,(32.,.4),dict(core=np.zeros((len(d),2)),shift=np.c_[times,2*times]))[0]
    assert row['archive_error']<1e-8
    np.testing.assert_allclose(row['shift'],[2.,-4.],atol=1e-8)
    stats = edge.contrast([row,dict(row,edge=.25,shift=row['core'])],'core','shift')
    np.testing.assert_allclose(stats['rim_offset'],[-1.,-2.],atol=1e-8)
    assert not stats['within03']
