"""Post-lock diagnostics. Keep the paired decision immutable."""
import os
from pathlib import Path
import pandas as pd
import numpy as np
from .io import read_summary,save_json,digest
from . import closure_panels_v210,chromatic_conditions_v29,residual_density_v28
from .closure_check_v210 import sandwich,subset
from .closure_pilot_v210 import frames
from .closure_diagnostics_v210 import positions
from .production_targets_v27 import context
from .final_model_v211 import CORE,KINDS,colour

def explain(b,w):
    receipt=read_summary(w/'decision.json')
    assert digest(w/'private_positions.parquet')==receipt['positions']
    g=pd.read_parquet(w/'private_positions.parquet',filters=[('role','=','fresh')])
    chromatic_conditions_v29.DATA=g
    partial=[chromatic_conditions_v29.analyse(('fresh',k),2) for k in KINDS]
    f=colour(pd.read_parquet(w/'private_confirm.parquet'))
    f=f.loc[f.physical_id.isin(g.physical_id)].copy()
    _,models,_,_=context(b)
    fit=read_summary(w/'core.json')
    frame=frames(w)
    assert receipt['test']=='core'
    # Hold the other-night comparison positions fixed, or update them too.
    # The direct zenith vector has exactly zero same-visit transverse component.
    out={}
    for name,h,v in [('full',fit,frame),('direct',fit,{k:(np.zeros_like(t[0]),) for k,t in frame.items()}),
                     ('reference',dict(terms=fit['terms'],coefficient=np.zeros(len(CORE))),frame)]:
        a=positions(f,h,models,v)
        assert len(a)==len(g)
        a['Z']=g.Z.to_numpy()
        np.testing.assert_array_equal(a.physical_id,g.physical_id)
        check=sandwich(a,CORE)
        if name=='full':
            np.testing.assert_allclose(check['point'],receipt['geometry']['point'],atol=1.e-6)
        cross=(a.prediction_n*a.ze-a.prediction_e*a.zn)/a.tan
        if name=='direct':assert abs(cross).max()<1.e-7
        after={k:sandwich(a,(k,)) for k in CORE}
        a['newperp']=a.rawperp-cross
        fixed=sandwich(a,CORE)
        out[name]=dict(dynamic=check,fixed=fixed,bands=after,max_visit_projection=abs(cross).max())
        print(name,check['point'],fixed['point'],flush=True)
    save_json(w/'science.json',dict(decision=digest(w/'decision.json'),partial=partial,split=out))

def run(b):
    w=b/'v2.11'
    if not (w/'native.json').exists():
        save_json(w/'native.json',dict(scale=16,local=subset(b,True,w)))
    if not (w/'fig3.json').exists():
        residual_density_v28.run(b,w/'fig3.json',2)
    if not (w/'panels.json').exists():
        closure_panels_v210.run(b,w)
    explain(b,w)

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
