"""Paired sky-plane diagnostics under the actual final reference, never refit a coefficient."""
import os
from pathlib import Path
import numpy as np
import pandas as pd
from .production_targets_v27 import context
from .unified_transfer_v212 import slope
from .unified_model_v212 import CORE,colour,support,design,clean
from .closure_diagnostics_v210 import positions
from .final_pairs_v211 import hist
from .io import digest,read_summary,save_json

def sample(b,label):
    w=b/'v2.12' if label=='QSO' else b/'v2.9'
    name={'QSO':'confirm','galaxy':'galaxies_cg','star':'dr3'}[label]
    path=w/('private_'+name+'.parquet')
    receipt=w/('confirmation.json' if label=='QSO' else name+'.json')
    assert digest(path)==read_summary(receipt)['sha']
    a=pd.read_parquet(path)
    if label=='galaxy':
        a=a[a.is_holdout].copy()
        a['pointlike']=False
        a['geom']=a.sec_z.between(1,5)
        a['chrom']=a.supported
        a['magok']=False
        return a
    if label=='star':
        p=b/'v2.7/main-production/origins'
        r=pd.concat([pd.read_parquet(p/(n+'.parquet'),columns=['physical_id','magnitude_error_median'],
                     filters=[('physical_id','in',u.physical_id.unique().tolist())]) for n,u in a.groupby('origin')])
        a['magnitude_error_median']=a.physical_id.map(r.drop_duplicates('physical_id').set_index('physical_id').magnitude_error_median)
    a=support(colour(a))
    a['supported']=a.chrom&a.geom
    if label=='QSO':
        a['supported'] &= (a.kind.ne('APO/r')|a.obs_ri.between(-1.,2.5))
        a['dc']=np.where(a.survey.eq('SDSS'),a.obs_ri-.3,a.dc)
    return a

def run(b):
    w=b/'v2.12'
    meta=w/'production/reference.json'
    ref=read_summary(meta)
    model=read_summary(w/'lock.json')['model']
    _,models,sha,_=context(b)
    assert sha==ref['parent'] and ref['adoption']==digest(w/'adoption.json')
    diff=[]
    for k,m in enumerate(models):
        p=w/f'production/reference/component-{k:04d}/adopted.npz'
        assert digest(p)==ref['components'][k]['sha']
        with np.load(p) as data:diff.append((data['position']-m[2],))
    out=dict(reference=digest(meta))
    for label in ['star','galaxy','QSO']:
        z=positions(sample(b,label),model,models,diff,design=design)
        out[label]={}
        for band,g in z.groupby('kind'):
            r=dict(axes=slope(g))
            if band in CORE:
                for tag in ['rawpar','newpar','rawperp','newperp']:
                    r[tag]=hist(g,'predictor',tag,np.linspace(-1.5,2.5,41),np.linspace(-200.,200.,101))
            out[label][band]=r
        print(label,len(z),flush=True)
    save_json(w/'directions_final.json',clean(out))

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
