import numpy as np
import pandas as pd
import pytest
from deep_pm.production_targets_v27 import fit_row
from deep_pm.unified_selection_v27 import photometric_visits, source_photometry, target_mask


def test_valid_r_survives_exclusion_from_astrometry():
    d=pd.DataFrame(dict(detection_id=["a","b"],survey=["NSC","NSC"],band=["g","r"],
                       ra_deg=[3.,3.],dec_deg=[1.,1.],observation_time=[55000.,56000.],
                       sigma_east_mas=[400.,np.nan],sigma_north_mas=[42.,10.],
                       magnitude=[20.,22.7],magnitude_error=[.1,.2],quality_flags=["0","0"]))
    assert target_mask(d,None).tolist()==[True,False]
    result=source_photometry(photometric_visits(d,None),np.arange(2),np.array([0]))
    assert result["select_mag"]==22.7 and result["phot_only_r_count"]==1


def test_adopted_native_variance_budget():
    visits=np.arange(4)
    group=np.array(["SDSS:1","NSC:1","NSC:2","NSC:3"])
    epoch=np.array([2001.,2014.,2015.,2019.])
    xy=(epoch-2015.5)[:,None]*np.array([3.,4.])[None,:]
    p=np.broadcast_to(np.eye(2)*2900,(4,2,2))
    raw=np.broadcast_to(np.eye(2)*400,(4,2,2))
    model=((10.,0.),group,np.zeros((4,2)),np.zeros((4,48,2)),np.zeros((4,2,2)),"abc")
    result=fit_row(visits,(np.array(["SDSS","NSC","NSC","NSC"]),np.zeros(4,int),visits,
                          xy,epoch,p,raw,epoch,group,group),[model])
    np.testing.assert_allclose([result["pm_e"],result["pm_n"]],[3,4],atol=1e-8)
    terms=np.sum([result[k] for k in ["sdss_var","nsc_var","floor_var","shared_reference_var"]],axis=0)
    np.testing.assert_allclose(terms,np.diag(np.reshape(result["cov4"],(4,4)))[[1,3]])


def test_physical_ownership_quarantines_nonnested_competitors(tmp_path):
    duckdb=pytest.importorskip("duckdb")
    pa=pytest.importorskip("pyarrow")
    from deep_pm.production_closure_v27 import create_index,partitions,conflicts
    ids=[["a","b"],["a","b"],["a","b","c"],["p","q"],["q","r"],["z"]]
    data=pa.table(dict(physical_id=["A","A","B","C","D","E"],origin=["X","Y","X","X","X","X"],
        owner=["X"]*6,status=["finite"]*6,reference_model_sha=["m"]*6,
        fit_member_sha=["A","A","B","C","D","E"],ra_deg=[1.]*6,dec_deg=[2.]*6,
        pm_e=[3.]*6,pm_n=[4.]*6,ids=ids))
    with duckdb.connect() as db:
        db.register("raw",data)
        create_index(db)
        conflicts(db,partitions(db,tmp_path))
        assert db.sql("SELECT physical_id FROM accepted_unlabelled ORDER BY physical_id").fetchall()==[("B",),("E",)]
