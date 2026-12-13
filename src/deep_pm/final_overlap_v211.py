"""Strictly unseen physical units and verification of redundant staging copy."""
from pathlib import Path
import os
import pandas as pd
from .io import read_summary,digest,save_json
from .closure_decision_v210 import details
from .closure_pilot_v210 import score
from .final_model_v211 import colour, KINDS, CORE

def run(b):
    w=b/'v2.11'
    p=w/'private_confirm.parquet'
    assert digest(p)==read_summary(w/'confirmation.json')['sha']
    a=pd.read_parquet(p)
    tmp=w/'private_pilot.parquet'
    if tmp.exists():
        orig=pd.read_parquet(tmp)
        assert a.role.eq('fresh').all()
        same=orig.drop(columns='role').equals(a.drop(columns='role'))
        save_json(w/'staging.json',dict(same_except_role=same,confirmed=digest(p),copy=digest(tmp),rows=len(a),
            staging_roles=orig.role.value_counts().to_dict(),bytes=tmp.stat().st_size))
        del orig
    v=colour(a)
    f=pd.read_parquet(w/'private_result.parquet')
    assert digest(w/'private_result.parquet')==read_summary(w/'paired.json')['sha']
    f=f[f.zone.eq(3)&f.refmag.between(21,23.5,inclusive='left')]
    path=b/'v2.9/private_pilot.parquet'
    assert digest(path)==read_summary(b/'v2.9/pilot.json')['sha']
    t=colour(pd.read_parquet(path,filters=[('role','=','train'),('night_test','=',False),('cell_test','=',False)]))
    t=t[t.supported & t.kind.isin(KINDS)]
    sets={k:v.loc[v[k].isin(t[k])|v[k].isna(),'physical_id'] for k in ['night','group','cell']}
    direct=v.kind.isin(CORE)&v.supported
    sets.update(no_direct=v.loc[direct,'physical_id'],used_direct=v.loc[direct,'physical_id'])
    sets['no_colour']=v.loc[v.p11.notna()&v.dc.notna(),'physical_id']
    out={}
    for k,excluded in sets.items():
        a=f[f.physical_id.isin(excluded).eq(k=='used_direct')].reset_index(drop=True)
        out[k]=dict(n=len(a),field=[score(a,c) for c in ('base','core')],rows=details(a,'core'))
    save_json(w/'independence.json',dict(endpoint=digest(w/'endpoint.json'),cases=out))
    print({k:d['n'] for k,d in out.items()})

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
