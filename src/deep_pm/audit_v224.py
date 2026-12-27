"""Clean-room, read-only end checks. No release writers or unsealing."""
import os
from pathlib import Path
import numpy as np
import pandas as pd
import healpy as hp
from .io import digest,read_summary,save_json
from .catalogue_v223 import Catalogue
from .accept_verify_v223 import state
from .accept_quality_v223 import clean
from .accept_final_v223 import parity
from .selection_v224 import run as replay_selection
from .predict_v224 import main as replay_prediction
from .verifycluster_v224 import verify
from .verifyphysics_v224 import recheck

def anchor(b,d):
    w=b/'v2.23'
    plan=read_summary(Path('results/summary/v224_plan.json'))
    assert digest(w/'release.json')==plan['release'] and digest(b/'v2.12/release.json')==plan['J']
    old=read_summary(d/'public/preflight.json')['inputs']
    for f,v in old.items():assert digest(w/f)==v
    with Catalogue(w/'release.json') as c:
        binding=read_summary(w/'private_dependencies.json')
        assert state(b,binding['files'])==binding['stat']
        for p,m in zip(c.fileset,c.meta['partitions']):
            assert p.stat().st_size==m['bytes'] and read_summary(p.with_suffix('.json'))==m
        records=pd.read_parquet(w/'private_examples.parquet')
        db=c.db
        db.register('examples224',records[['physical_id']])
        tab=db.sql('select * from catalogue semi join examples224 using(physical_id) order by physical_id').df()
        x=c.details(tab)
        assert parity(x)==parity(records)
        cols=['physical_id','passes','high_quality','primary_sample','pm_e','pm_n','ve','vn','cen','r','ra_deg','dec_deg','reference_used']
        pd.testing.assert_frame_equal(x[cols].reset_index(drop=True),records[cols].reset_index(drop=True),
                       check_exact=True,check_dtype=False)
        summary=dict(J=plan['J'],release=plan['release'],partitions=len(c.fileset),nfiles=len(c.files),
              bound_bytes=sum(k[2] for k in binding['stat'].values()),matched=len(binding['stat']),examples=parity(x))
        print('COLD',summary,flush=True)
    return summary

def cell_check(d):
    # New process, no v224 cell file. Recompute directly from the signed joint index.
    from .roles_v224 import db224
    with db224() as db:
        x=db.sql(f"""select ra_deg,dec_deg,pm_e,pm_n,spec,r from read_parquet('{d}/private_index.parquet')
          where primary_sample and r>=21 and r<23 and status='finite' and
          ((confirmed and not trained and spec) or (held and not spec))""").df()
    k=hp.ang2pix(32,x.ra_deg.to_numpy(),x.dec_deg.to_numpy(),lonlat=True)
    g=x.groupby([k,(~x.spec)*2+(x.r>=22).astype(int)])
    m=g[['pm_e','pm_n']].median()
    keep=g.size().unstack(fill_value=0).min(axis=1)>=10
    v=m.unstack().loc[keep].values.reshape(-1,2,4)
    a=v@np.array([-1.,1.,1.,-1.])
    target=read_summary(d/'public/selection.json')['results']['historical_cells']['raw']['ge10']
    assert len(v)==target['cells']==611
    np.testing.assert_allclose(a.mean(0),target['value'],atol=1.e-8)
    return dict(cells=len(v),dd=a.mean(0))

def run(b):
    assert __debug__ and os.environ['SLURM_JOB_ID']
    d=b/'v2.24'
    assert (d/'public/fields.json').exists() and (d/'public/cluster.json').exists()
    res=anchor(b,d)
    replay_selection(b,check=True)
    res['reproduction']=cell_check(d)
    res['cluster']=verify(b,d)
    print('cluster ok',flush=True)
    res['stellar']=recheck(b,d)
    print('gaia ok',flush=True)
    res['prediction_fold2']=replay_prediction(d,replay=True)
    assert res['prediction_fold2']['qso']>0
    s=read_summary(d/'public/predict.json')
    for k,a in s['products'].items():
        assert digest(d/f'private_{k}_predictions.parquet')==a['sha']
    res['files']={p.name:digest(p) for p in sorted((d/'public').glob('*.json')) if p.stem not in ('audit','ledger')}
    save_json(d/'public/audit.json',clean(res))
    print('AUDIT_OK',flush=True)
if __name__=='__main__':
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
