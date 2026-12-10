import numpy as np
import pandas as pd
from astropy.time import Time
from deep_pm.unified_selection_v27 import locus, observing_night, target_mask, physical_row
from deep_pm.robust_transfer_v27 import transfer
from deep_pm.coordinate_metric import fit_vector_motion


def test_finite_large_error_and_missing_photometry_are_admitted():
    d=pd.DataFrame(dict(detection_id=["a","b","c","d"],survey=["SDSS","SDSS","NSC","NSC"],
       sigma_east_mas=[3000.,20.,458.,50.],sigma_north_mas=50.,ra_deg=20.,dec_deg=10.,
       band=["r","r","Y","g"],quality_flags=[0,0,3,4],observation_time=55000.,magnitude=np.nan))
    early=pd.DataFrame(dict(flags=np.array([0,4],dtype=np.uint32),flags2=np.zeros(2,dtype=np.uint32)),index=["a","b"])
    np.testing.assert_array_equal(target_mask(d,early),[True,False,True,False])


def test_sdss_identity_is_exact_and_color_errors_use_shared_g():
    obj=(301<<48)|(1200<<32)|(5<<29)|(11<<16)|772
    assert physical_row("SDSS:"+str(obj))==(1200,5,11,772)
    p=pd.DataFrame(dict(g=[20.5],r=[20.],z=[19.82],eg=[.03],er=[.02],ez=[.025],ag=[.06],ar=[.04],az=[.02]))
    v=locus(p).iloc[0]
    assert v.locus_domain
    np.testing.assert_allclose(v.locus_se**2,.49*.03**2+2.89*.02**2+.025**2)


def test_local_night_groups_measurements_across_utc_midnight():
    utc=np.array([59000.98,59001.02,59001.98,59001.02])
    f=pd.DataFrame(dict(instrument=["c4d","c4d","c4d","SDSS"],survey=["NSC","NSC","NSC","SDSS"],
        exposure_id=["a","b","c","SDSS:100"],observation_time=Time(utc,format="mjd",scale="utc").tt.mjd))
    night=observing_night(f)
    assert night[0]==night[1] and night[1]!=night[2] and night[3]=="SDSS:100"


def test_robust_refit_zero_perturbation_and_common_group_shift():
    t=np.arange(2000.,2010.)
    xy=np.column_stack(((t-2004)*2,(t-2004)*7))
    cov=np.tile(np.eye(2)*2500.,(10,1,1))
    base=fit_vector_motion(xy,t,cov,2015.5)
    empty=np.zeros((48,len(t),2))
    out=transfer(xy,t,cov,empty,(20.,5.),np.zeros_like(xy),empty,base)
    np.testing.assert_allclose(out[0],[2,7],atol=1e-5)
    assert out[2]<1e-8
    common=np.repeat(np.random.default_rng(17).normal(size=(48,1,2)),len(t),axis=1)
    np.testing.assert_allclose(transfer(xy,t,cov,common,(20.,5.),np.zeros_like(xy),empty,base)[1],out[1],rtol=1e-8)
