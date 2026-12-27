import numpy as np
import pandas as pd
from deep_pm.predict_v224 import assign,fit,donors,frame_pred,far

def test_physical_partition_support_and_j_fallback():
    gen=np.random.default_rng(88)
    n=1100
    f=assign(pd.DataFrame(dict(physical_id=np.arange(n),cam='DECam',pointlike=True,
      ra_deg=(gen.normal(0,.2,n)%360),dec_deg=gen.normal(0,.3,n),
      r=21+gen.random(n),obs_gi=.7,origin='origin',
      pm_e=gen.normal(0,3,n),pm_n=gen.normal(0,4,n),
      run='early',night='late',maximum_group_leverage=.7,sdss_runs=1,ve=16.,vn=25.,cen=1.)))
    assert not far(f,0).any() and far(f,2).all()
    f.loc[:599,'ra_deg']=gen.uniform(80,240,600)
    f=assign(f)
    model=fit(f.iloc[:600]);model['strict']=None
    trees={k:donors(f.iloc[600:1000],model,True) for k in ('control','faint','galaxy')}
    q=f.iloc[1000:].copy()
    q.loc[1000,'mag']=4
    q.loc[1001,'ra_deg']=89.
    out,g=frame_pred(q,model,trees,'qso')
    assert not set(g.target).intersection(g.control)
    assert not out.local.iloc[:2].any() and out.z_e.iloc[0]==0
    assert out.z_n.iloc[1]==out.low_n.iloc[1] and out.local.sum()>90
    assert (out.zve*out.zvn>=out.zcen**2).all()
    q.pm_e+=55
    np.testing.assert_array_equal(frame_pred(q,model,trees,'qso')[0].z_e,out.z_e)
