"""Metadata-only origin selection. No science outcomes enter the ranking."""
import os
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
import pyarrow.parquet as pq
from concurrent.futures import ThreadPoolExecutor
from .io import digest,save_json,read_summary
from .chromatic_visits_v29 import key
from .production_science_v27 import gps_registration
BASE='83bcffaa47fc3a3d709cdef079d667d6f3b52e6932fe8413bec2f8b23810758b'
B=Path(os.getenv("PSCRATCH","."))/"deep-proper-motion"
W=B/"v2.13"
def selection():
    assert digest(B/'v2.12/release.json')==BASE
    entries=read_summary(B/'v2.4/joint/registration/private_full_coordinate_plan.json')['cores']
    by={e['core']:e for e in entries}
    old=set().union(*(read_summary(B/f'v2.{v}/private_visit_design.json')['origins'] for v in (9,10,11,12)))
    gps={e['core'] for e in gps_registration(B,entries)[2]}
    hlc={p.stem for p in (B/'v2.5/private_s82_exit').glob('*.parquet')}
    dr=set(pd.read_parquet(B/'v2.9/private_dr3.parquet',columns=['origin']).origin)
    order=lambda x:key('v213:'+str(x))
    names=sorted(set(by)-old,key=order)[:950]+sorted(hlc&set(by),key=order)[:155]+sorted(gps&set(by),key=order)[:125]+sorted(dr)
    def inspect(n):
        p=B/'v2.6/visits'/(n+'.parquet')
        q=Path(by[n]['source'])
        if not p.exists() or not (q/'validation/gaia.csv').exists() or not (B/'v2.12/production/delta'/p.name).exists():return
        m=pd.read_parquet(p,columns=['reference','is_holdout','instrument','band','survey','observation_time','group'],use_threads=False)
        t=m[~m.is_holdout]
        v=t[t.survey.eq('NSC')]
        if v.reference.nunique()<20 or not t.survey.eq('SDSS').any():return
        return dict(name=n,roles=[k for k,s in [('fresh',set(by)-old),('hlc',hlc),('gps',gps),('dr',dr)] if n in s],
             ref=t.reference.nunique(),size=(q/'detections.csv').stat().st_size,groups=t.group.nunique(),
             nights=np.floor(v.observation_time).nunique(),counts=(v.instrument.astype(str)+'/'+v.band.astype(str)).value_counts().to_dict())
    with ThreadPoolExecutor(18) as pool:rows=[r for r in pool.map(inspect,dict.fromkeys(names)) if r]
    allbands=sorted({k for r in rows for k in r['counts']})
    print('available',len(rows),allbands,flush=True)
    chosen={}
    for band in allbands:
        z=[r for r in rows if r['counts'].get(band,0)>80 and r['size']<2.e9]
        z.sort(key=lambda r:(-min(1200,r['counts'][band]),order(r['name'])))
        chosen.update({r['name']:r for r in z[:9]})
    for tag,count in [('dr',20),('hlc',24),('gps',25),('fresh',50)]:
        z=[r for r in rows if tag in r['roles'] and r['size']<2.e9]
        z.sort(key=lambda r:order(r['name']))
        print(tag,len(z),flush=True)
        chosen.update({r['name']:r for r in z[:count]})
    assert chosen
    print('selected',len(chosen),sum(r['size'] for r in chosen.values())/1e9,flush=True)
    save_json(W/'private_selection.json',dict(entries=chosen,anchor=BASE,code=digest(Path(__file__))))
    n=next(iter(chosen))
    for p in [B/'v2.6/visits'/(n+'.parquet'),B/'v2.12/production/owners'/(n+'.parquet'),B/'v2.12/production/private_motion.parquet',
              B/'v2.9/adopted/v2.8/adoption/science/private_spectra.parquet',B/'v2.11/private_HLC.parquet']:
        print(p.parent.name,pq.ParquetFile(p).schema_arrow.names,flush=True)
    print('visit types',pd.read_parquet(B/'v2.6/visits'/(n+'.parquet')).dtypes.to_dict())
    with fits.open(next(Path('/global/cfs/cdirs/cosmo/data/gaia/dr3/fits').glob('GaiaSource_*.fits'))) as f:
        print('DR3',[x for x in f[1].columns.names if any(s in x.lower() for s in ['dup','non_single','visibility','ipd','ruwe','excess_noise'])])
if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    selection()
