"""Offline selection checks. No proper motions enter the rank."""
import numpy as np

from deep_pm.stellar_fresh_v218 import matrix, select


def test_distinct_photometry_and_empty_support():
    m = matrix([21,22,22.5,23,23.5,np.nan,20],[21,22.1,22.499,22.8,22.,np.nan,20])
    assert m.sum()==7 and m[4,3]==1 and m[6,6]==1
    assert m[:,4].sum()==0 and m[4].sum()==1
    assert matrix([],[]).shape==(7,7)


def test_disjoint_star_and_qso_design():
    def row(i,role):
        return dict(name=f'{role}-{i}',roles=[role],stars=int(role!='fresh'),
                    external_faint=i,ground_faint=i,runs=[str(i)],new_runs=0,
                    new_nights=1,new_exp=1)
    rows = [row(i,role) for role in ('gps','hlc','fresh') for i in range(25)]
    chosen = select(rows)
    assert len(chosen)==36 and set(chosen)==set(select(rows[::-1]))
    assert all(sum(tag in r['roles'] for r in chosen.values())==n
               for tag,n in [('hlc',16),('fresh',10),('gps',10)])
    assert 'hlc-24' in chosen and 'hlc-0' not in chosen
    assert len(select([row(i,'fresh') for i in range(22)]))==20
