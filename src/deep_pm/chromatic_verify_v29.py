"""Single pass over the adopted release: external uncertainties, opportunity and controls."""
from pathlib import Path
import os
import numpy as np
import pandas as pd
import duckdb
from .io import read_summary,digest,save_json
from .alias_closure_v25 import literal
from .stripe82_comparison_v24 import binomial
from .chromatic_pilot_v29 import pm_summary
from .chromatic_motion_v29 import extra_mask,INCLUSION

def uncertainty(frame):
    x=frame.loc[frame.matched]
    d=x[['dm_e','dm_n']].to_numpy()
    e=x[['error_e','error_n']].to_numpy()
    s=x[['master_e','master_n']].to_numpy()
    usable=np.isfinite(d+s+e).all(1)&(e>0).all(1)&(s>0).all(1)
    v=np.hypot(frame.dm_e,frame.dm_n)
    res=dict(parent=len(frame),position=binomial(int(frame.matched.sum()),len(frame)),
       shifted=binomial(int(frame.shifted.sum()),len(frame)),vector=binomial(int((frame.matched&(v<=np.maximum(10,.15*frame.speed))).sum()),len(frame)),
       errors=int(usable.sum()),matched=pm_summary(d) if len(x) and np.isfinite(d).all() else None)
    if usable.any():
        d,e,s=(p[usable] for p in (d,e,s))
        res['external_median_error']=np.median(e,axis=0)
        res['joint_median_error']=np.median(s,axis=0)
        res['rho_sensitivity']=[]
        for rho in [0.,.25,.5]:
            z=d/np.sqrt(e*e+s*s-2*rho*s*e)
            res['rho_sensitivity'].append(dict(rho=rho,axes_1sigma=np.mean(abs(z)<=1,axis=0),
                axes_2sigma=np.mean(abs(z)<=2,axis=0),standardized_nmad=1.4826*np.median(abs(z-np.median(z,axis=0)),axis=0)))
    return res

def external(b,out):
    where=b/'v2.7/main-production/closure/science-readback'
    signed=[where/(str(i)+'.parquet') for i in range(32)]
    for path in signed:
        assert read_summary(path.with_suffix('.json'))['sha256']==digest(path)
    science=out/'science'
    a=pd.read_parquet(science/'private_HLC.parquet')
    errors=b/'v2.4/joint/assessment/s82/private_pairs.parquet'
    assert digest(errors)==read_summary(b/'v2.6/public/v26_stripe82_all_owners_summary.json')['hlc']
    a=a.merge(pd.read_parquet(errors,columns=['identity','se_e','se_n']),on='identity',how='left',validate='one_to_one')
    a=a.rename(columns={'se_e':'error_e','se_n':'error_n'})
    a['speed']=np.hypot(a.pm_e,a.pm_n)
    z=pd.read_parquet(science/'private_GPS1+.parquet').rename(columns={'rmag':'r','e_pmxRA':'error_e','e_pmxDE':'error_n'})
    z['speed']=np.hypot(z.pmxRA,z.pmxDE)
    db=duckdb.connect()
    db.execute("SET threads=24")
    db.execute("SET memory_limit='92GB'")
    db.execute("SET temp_directory=?",[os.environ['TMPDIR']])
    db.execute(f"ATTACH {literal(out/'amendments.duckdb')} AS adopted (READ_ONLY)")
    wanted=pd.concat([f[['ground_id']] for f in [a,z]]).dropna().drop_duplicates()
    db.register('want',wanted)
    db.read_parquet(list(map(str,signed))).create_view('frozen')
    pairs=db.sql("""WITH states AS (
        SELECT physical_id AS ground_id,se_e AS master_e,se_n AS master_n FROM frozen
        SEMI JOIN want ON physical_id=ground_id ANTI JOIN adopted.aliases ON physical_id=previous_id
        UNION ALL SELECT physical_id AS ground_id,sqrt(cov4[6]),sqrt(cov4[16]) FROM adopted.additions
        SEMI JOIN want ON physical_id=ground_id) SELECT * FROM states""").fetchdf()
    assert len(pairs)==len(wanted) and pairs.ground_id.is_unique
    db.close()
    rows=[]
    for tag,t in [('HLC',a),('GPS1+',z)]:
        f=t.merge(pairs,on='ground_id',how='left',validate='many_to_one')
        f['magnitude']=pd.cut(f.r,[16,20,21,22,23,23.5],right=False)
        for mag,g in f.groupby('magnitude',observed=True):
            rows.append(dict(catalogue=tag,magnitude=str(mag),key='all',**uncertainty(g)))
            if tag=='GPS1+':
                choices=['Flag',pd.cut(g.Nobs,[0,5,10,20,np.inf],right=False)]
                for choice in choices:
                    for k,h in g.groupby(choice,observed=True):
                        if len(h)>=30:
                            rows.append(dict(catalogue=tag,magnitude=str(mag),key=str(getattr(choice,'name',choice))+'='+str(k),**uncertainty(h)))
    save_json(science/'external.json',dict(rows=rows,adopted=digest(out/'staged.json'),
       scope='HLC se_e,se_n; GPS1+ e_pmxRA,e_pmxDE, Nobs and Flag (VOTable data-combination flag). Fixed-vector recovery counts all opportunities. Cross-survey covariance is not recorded, rho is sensitivity, not an estimate.'))

def motion(b,out):
    root=b/'v2.9'
    science=out/'science'
    path=root/'private_eligible.parquet'
    assert digest(path)==read_summary(root/'opportunities.json')['sha']
    n=pd.read_parquet(path)
    g=pd.read_parquet(science/'private_held_dr3.parquet')
    g=g.join(n.native,on='physical_id',validate='many_to_one')
    assert not g.native.isna().any() and len(g)==2*len(n)
    g['mag_bin']=pd.cut(g.phot_g_mean_mag,[0,16,18,20],right=False)
    g['speed_bin']=pd.cut(g.speed,[50,100,300,1000,2000.0001],right=False)
    g['span_bin']=pd.cut(g.span,[0,5,10,15,20,np.inf],right=False)
    stats=[]
    for stage,f in g.groupby('stage'):
        for name in ['speed_bin','span_bin','mag_bin','density_bin']:
            for m,z in f.groupby(name,observed=True):
                for k in ['opportunity','native']:
                    s=z.loc[z[k]]
                    if len(s):
                        stats.append(dict(stage=stage,dimension=name,bin=str(m),condition=k,
                           n=len(s),recovery=binomial(int(s.recovered.sum()),len(s))))
    save_json(science/'native.json',dict(opportunity=digest(root/'opportunities.json'),
                  held=digest(science/'held_motion.json'),rows=stats))
    old=b/'v2.8'
    ground=old/'ground-seeds'
    files=[ground/('%02d.parquet'%r['bucket']) for r in read_summary(ground/'summary.json')['partitions']]
    x=pd.concat([pd.read_parquet(p,columns=['physical_id','speed','mode','r']) for p in files])
    y=pd.read_parquet(old/'gaia-opportunity/private_opportunities.parquet')
    y=y.loc[y['mode']=='gaia_seed',['physical_id','speed','mode','phot_g_mean_mag']].rename(columns={'phot_g_mean_mag':'r'})
    seeds=pd.concat([x,y],ignore_index=True)
    seeds['assisted']=seeds['mode']=='gaia_seed'
    seeds['control']=(pd.util.hash_pandas_object(seeds.physical_id,index=False).to_numpy()%16==0)|extra_mask(seeds.physical_id,seeds['mode'])
    files=[str(f) for p in (old,root/'controls/v2.8') for f in (p/'motion-evidence/refits').glob('*.evidence.parquet')]
    with duckdb.connect() as db:
        db.execute(f"ATTACH {literal(out/'amendments.duckdb')} AS adopted (READ_ONLY)")
        db.read_parquet(files,union_by_name=True).create_view('trials')
        passed=db.sql("""SELECT t.seed,t.trial,t.speed AS fitted,t.physical_id AS target FROM trials t
           WHERE t.route<>'gaia_holdout' AND ((t.trial='actual' AND t.physical_id IN (SELECT physical_id FROM adopted.rows))
            OR (t.trial<>'actual' AND t.outcome='control_pass'))""").fetchdf()
    bands=[50,100,300,1000,2000.0001]
    summary=[]
    for name,h in seeds.groupby('assisted'):
        route='Gaia-assisted' if name else 'ground'
        for trial in ['actual','shifted','incoherent']:
            j=h if trial=='actual' else h.loc[h.control]
            j=j.merge(passed.loc[passed.trial==trial],left_on='physical_id',right_on='seed',how='left',validate='one_to_one')
            for speed,s in j.groupby(pd.cut(j.speed,bands,right=False),observed=True):
                summary.append(dict(route=route,trial=trial,input_speed=str(speed),n=len(s),
                    unique_targets=s.target.nunique(),pass_rate=binomial(int(s.fitted.notna().sum()),len(s)),
                    inclusion=1 if trial=='actual' else INCLUSION[route],fitted_counts=np.histogram(s.fitted.dropna(),bands)[0]))
    save_json(science/'control_rates.json',dict(staged=digest(out/'staged.json'),plan=digest(root/'power.json'),
              strata=summary,scope='Trials per seed; unique actual target IDs may overlap routes and speed bins.'))

if __name__=='__main__':
    assert os.environ.get('SLURM_JOB_ID')
    b=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    out=b/'v2.9/adopted/v2.8/adoption'
    external(b,out)
    motion(b,out)
