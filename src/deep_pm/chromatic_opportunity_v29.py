"""Freeze the native-fit denominator independently of any adopted high-motion alias."""
import os
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
import duckdb
from .io import save_json,digest,read_summary
from .unified_selection_v27 import sdss_rows,native_quality
from .chromatic_visits_v29 import SDSS
from .production_targets_v27 import context,physical_groups
from .astrometry import years

def flag_part(task):
    path,ids=task
    proof=path.with_suffix('.json')
    from hashlib import sha256
    token=sha256('\n'.join(ids).encode()).hexdigest()
    if proof.exists() and read_summary(proof)['input']==token and read_summary(proof)['sha']==digest(path):
        return
    f=sdss_rows(ids,SDSS)
    inputs=f.attrs.get('published_fields',[])
    f=f[['flags','flags2']].reset_index()
    f.attrs.clear()
    f.to_parquet(path,index=False)
    save_json(proof,dict(input=token,sha=digest(path),fields=inputs))

def run(b):
    w=b/'v2.8'
    root=b/'v2.9'
    inputs=root/'flags'
    inputs.mkdir(exist_ok=True)
    actual=w/'adoption/science/private_held_dr3.parquet'
    evidence=w/'motion-evidence/evidence.duckdb'
    with duckdb.connect(str(evidence),read_only=True) as db:
        db.execute("SET threads=18")
        db.execute("SET memory_limit='76GB'")
        db.execute("SET temp_directory=?",[os.environ['TMPDIR']])
        f=db.sql("""SELECT seed,detection_id,exposure_id,detector_id,observation_time,survey,band,
                 quality_flags,sigma_east_mas,sigma_north_mas FROM
            (SELECT *,lead(chi2_pred) OVER visits AS runner,row_number() OVER visits AS rank FROM edges
             WHERE trial='actual' AND route='gaia_holdout' WINDOW visits AS
             (PARTITION BY seed,survey,exposure_id ORDER BY chi2_pred,detection_id)) t
            WHERE rank=1 AND (runner IS NULL OR runner-chi2_pred>=9)""").fetchdf()
    parent=pd.read_parquet(actual,columns=['physical_id','stage','opportunity','possible_hits'])
    parent=parent.loc[parent.stage=='adopted'].set_index('physical_id',verify_integrity=True)
    assert parent.opportunity.sum()==275079
    hits=f.groupby('seed').size().reindex(parent.index,fill_value=0)
    assert np.array_equal(hits,parent.possible_hits)
    f=f.loc[f.seed.isin(parent.index[parent.opportunity])].reset_index(drop=True)
    ids=sorted(f.detection_id[f.survey=='SDSS'].unique())
    print('Raw held visits',len(f),'individual SDSS flags needed',len(ids),flush=True)
    tasks=[(inputs/('%04d.parquet'%i),chunk.tolist()) for i,chunk in enumerate(np.array_split(np.array(ids),240)) if len(chunk)]
    with ProcessPoolExecutor(max_workers=30) as pool:
        for i,_ in enumerate(pool.map(flag_part,tasks)):
            if i%20==0: print('Verified flags',i,len(tasks),flush=True)
    early=pd.concat([pd.read_parquet(p) for p,_ in tasks],ignore_index=True).set_index('detection_id',verify_integrity=True)
    groups,_,ver,_=context(b)
    _,_,f['component'],_=physical_groups(f,groups)
    good=native_quality(f,early)
    f['year']=np.floor(years(f.observation_time)).astype(int)
    clean=f.loc[good & f.component.ge(0)].copy()
    s=clean.groupby('seed').agg(n=('detection_id','nunique'),surveys=('survey','nunique'),
            comps=('component','nunique'),years=('year','nunique'),span=('observation_time',lambda x:(x.max()-x.min())/365.25))
    r=parent.join(s).fillna(0)
    r['native']=r.opportunity&r.n.ge(4)&r.surveys.eq(2)&r.comps.eq(1)&r.years.ge(3)
    out=root/'private_eligible.parquet'
    r.to_parquet(out)
    save_json(root/'opportunities.json',dict(sha=digest(out),baseline=digest(actual),reference=ver,
      parent=len(r),searchable=int(r.opportunity.sum()),native_fit=int(r.native.sum()),failed_flags=int((~good).sum()),
      scope='Unique held DR3 targets. Native opportunity requires ≥4 distinct valid unambiguous visits, both surveys, ≥3 Julian years and one common reference component. Before competition, ownership, magnitude or prediction cuts.'))

if __name__=='__main__':
    assert os.environ.get('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
