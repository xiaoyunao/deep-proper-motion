"""Report actual train/test physical overlap and original-resolution QSO panels."""
import os
from pathlib import Path
import pandas as pd
import numpy as np
from .io import digest,read_summary,save_json
from .final_pairs_v211 import hist
from .final_model_v211 import colour,CORE
from .closure_scope_v210 import locate,read_scope

def run(b):
    w=b/'v2.11'
    a=b/'v2.9/adopted/v2.8/adoption/science/private_spectra.parquet'
    assert digest(a)==read_summary(w/'pairs.json')['spectra']
    q=pd.read_parquet(a,columns=['valid','mode','r','ra','dec','pm_e','pm_n'])
    q=q[q.valid & q['mode'].eq('joint_multi_epoch') & q.r.between(20,23.5,inclusive='left')]
    q=q[locate(q.ra.to_numpy(),q.dec.to_numpy(),*read_scope(b))==3]
    h=[hist(q,'r','pm_'+k,np.linspace(20,23.5,71),np.arange(-40,41)) for k in 'en']
    del q
    p=b/'v2.9/private_pilot.parquet'
    assert digest(p)==read_summary(b/'v2.9/pilot.json')['sha']
    t=pd.read_parquet(p,filters=[('role','=','train'),('night_test','=',False),('cell_test','=',False)])
    t=colour(t)
    t=t[t.supported & t.kind.isin(['APO/r',*CORE])]
    a=w/'private_confirm.parquet'
    assert digest(a)==read_summary(w/'confirmation.json')['sha']
    v=colour(pd.read_parquet(a))
    x=pd.read_parquet(w/'private_result.parquet')
    ids=x.loc[x.zone.eq(3)&x.refmag.between(21,23.5,inclusive='left'),'physical_id']
    v=v[v.physical_id.isin(ids)]
    assert v.physical_id.nunique()==len(ids)
    d={}
    for k in ['physical_id','group','night','cell']:
        m=v[k].isin(t[k])
        d[k]=dict(training=t[k].nunique(),confirmation=v[k].nunique(),shared=v.loc[m,k].nunique(),
                  number_without_overlap=len(ids)-v.loc[m,'physical_id'].nunique(),visits_shared=int(m.sum()))
    assert d['physical_id']['shared']==0
    outcomes=[]
    for label,f in v.groupby('kind'):
        outcomes.append(dict(kind=label,n=len(f),sources=f.physical_id.nunique(),group=f.group.nunique(),
             night=f.night.nunique(),missing=int(f.p11.isna().sum()),support=int(f.supported.sum()),
             usable=int((f.supported & f.kind.isin(CORE)).sum())))
    save_json(w/'support.json',dict(qso=h,test_visits=len(v),overlap=d,rows=outcomes))
    print('overlap',d,flush=True)

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
