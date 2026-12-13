"""Audit early input exclusions in a fixed subset of newly registered origins."""
from pathlib import Path
import os
import duckdb
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from .production_targets_v27 import context
from .closure_scope_v210 import locate,read_scope
from .chromatic_visits_v29 import native
from .io import read_summary,digest,save_json

def one(entry):
    b,groups,geom,spectra=SHARED
    p=b/'v2.7/main-production/origins'/(entry['core']+'.parquet')
    assert digest(p)==read_summary(p.with_suffix('.json'))[p.name]
    x=pd.read_parquet(p,columns=['physical_id','ids','native_flag_words','ra_deg','dec_deg','r'],
                        filters=[('mode','=','nsc_only')])
    x=x[locate(x.ra_deg.to_numpy(),x.dec_deg.to_numpy(),*geom)==3].copy()
    if not len(x):return pd.DataFrame()
    x['bin']=np.searchsorted([21,22,23,23.5],x.r,side='right')
    x['qso']=x.physical_id.isin(spectra)
    rows=[]
    flags={}
    for i,ids,fl in zip(x.physical_id,x.ids,x.native_flag_words):
        for did,word in zip(ids,fl):
            if did.startswith('SDSS:'):
                a,c=[int(v,16) for v in word.split(':')]
                flags[did]=not (a&0x40004 or (a&4096 and c&4096))
                rows.append((did,i))
    x['status']='no_attached_scan'
    if rows:
        f=native(Path(entry['source']),entry,set(flags))
        link=pd.DataFrame(rows,columns=['detection_id','physical_id'])
        f=link.merge(f,on='detection_id',validate='one_to_one')
        assert len(f)==len(link)
        valid=f.detection_id.map(flags)
        term=f.exposure_id+':'+f.detector_id.astype(str)
        support=valid & term.isin(groups)
        time=support & f.time_scale.eq('TT') & np.isfinite(f.observation_time)
        ok=time&(f.sigma_east_mas>0)&(f.sigma_north_mas>0)&np.isfinite(f.sigma_east_mas+f.sigma_north_mas)
        code=np.select([ok,time,support,valid],[4,3,2,1],default=0)
        why=f.assign(code=code).groupby('physical_id').code.max()
        x['status']=x.physical_id.map(why.map(dict(enumerate(['native','frame','no_verified_r_epoch',
             'uncertainty','remaining'])))).fillna('no_attached_scan')
    x['origin']=entry['core']
    return x[['origin','physical_id','bin','qso','status']]

def run(b):
    global SHARED
    w=b/'v2.10'
    names=read_summary(w/'private_visit_design.json')['origins'][:128]
    entries=read_summary(b/'v2.4/joint/registration/private_full_coordinate_plan.json')['cores']
    p=b/'v2.9/adopted/v2.8/adoption/science/private_spectra.parquet'
    q=pd.read_parquet(p,columns=['external','mode','r'])
    q=q[(q.r>=23)&(q.r<23.5)&(q['mode']=='nsc_only')]
    SHARED=b,set(context(b)[0]),read_scope(b),set(q.external)
    with ProcessPoolExecutor(max_workers=22) as pool:
        f=pd.concat(pool.map(one,[e for e in entries if e['core'] in names]),ignore_index=True)
    with duckdb.connect() as db:
        db.execute("SET threads=32")
        keys=b/'v2.7/main-production/closure/science-readback'
        db.read_parquet([str(keys/j) for j in read_summary(keys/'key_partitions.json')]).create_view('owners')
        db.register('claims',f)
        claims=len(f)
        f=db.sql('SELECT * FROM claims SEMI JOIN owners USING(physical_id,origin)').fetchdf()
        db.register('f',f)
        db.read_parquet(str(w/'scope/*.parquet')).create_view('accepted')
        t=db.sql("""SELECT bin,qso,f.status AS reason,count(*) AS n FROM f SEMI JOIN
                  (SELECT physical_id FROM accepted WHERE mode='nsc_only' AND zone=3) z USING(physical_id)
                   GROUP BY ALL""").fetchdf()
    assert f.physical_id.is_unique
    save_json(w/'early.json',dict(scope=digest(w/'scope/scope.json'),n_origins=len(names),claims=claims,owned=len(f),rows=t.to_dict('records')))
if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
