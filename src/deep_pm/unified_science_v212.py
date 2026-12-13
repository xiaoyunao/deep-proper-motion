"""Same signed spectroscopic and stellar identities; only the adopted state changes."""
import os,sys
from pathlib import Path
import duckdb
import numpy as np
import pandas as pd
from .io import read_summary,save_json,digest
from .final_pairs_v211 import subsets,hist
from .closure_readout_v210 import sky
from .final_external_v211 import analyse
from .unified_model_v212 import trends,clean
from .production_science_v27 import science_stats,PAIRED_R_EDGES
from .chromatic_verify_v29 import uncertainty

def open_sample(b):
    w=b/'v2.12'
    files=[w/'production/readout'/f'{k}.parquet' for k in range(33)]
    assert list(map(digest,files))==read_summary(w/'applied.json')['signatures']
    db=duckdb.connect()
    db.execute('set threads=36')
    db.execute("set memory_limit='210GB'")
    db.read_parquet([str(p) for p in files]).create_view('states')
    return db

def galaxy(b):
    with open_sample(b) as db:
        scope=b/'v2.10/scope'
        assert digest(scope/'scope.json')==read_summary(b/'v2.10/release.json')['scope']
        db.read_parquet([str(scope/f'{k}.parquet') for k in range(33)]).create_view('original')
        # Closure has just verified every original shard. Use actual old states
        # on these final-footprint identities, including J2015.5 boundary cases.
        g=db.sql("""select s.ra,s."dec",s.pm_e,s.pm_n,s.dominant_group,
                           o.held.e as basee,o.held.n as basen
          from states s join original o using (physical_id)
          where s.held and not reference_used and s.zone=3 and starts_with(s.mode,'joint')""").df()
        assert g.basee.notna().all() and g.basen.notna().all()
        crossings=db.sql("""select mode,span_years<1/365.25 as subday,count(*) as n,
            sum((old_zone<>zone)::int) as changed from states
            where hash(physical_id)%128=0 group by all""").df().to_dict('records')
    print('held galaxies',len(g),flush=True)
    save_json(b/'v2.12/gmaps.json',dict(n=len(g),cells=[sky(g,n) for n in (64,128)],
              stats=science_stats(g.pm_e,g.pm_n),before=science_stats(g.basee,g.basen),
              boundary_sample=crossings))

def stars(b):
    w=b/'v2.12'
    out={};mag={}
    for name,sha in read_summary(b/'v2.11/external_inputs.json').items():
        path=b/'v2.11'/('private_'+name+'.parquet')
        assert digest(path)==sha
        f=pd.read_parquet(path)
        with open_sample(b) as db:
            # Filtering labels first keeps this a hash semijoin in DuckDB 1.1.
            db.register('labels',f.loc[f.matched,['ground_id']])
            states=db.sql("""select physical_id,pm_e,pm_n,se_e,se_n,zone,mode,obs_gi,ra,"dec"
                 from states semi join labels on ground_id=physical_id""").df().set_index('physical_id')
        keep=f.matched
        g=states.reindex(f.loc[keep,'ground_id'])
        assert g.pm_e.notna().all() and (g['mode'].values==f.loc[keep,'mode'].values).all()
        f.loc[keep,'zone']=g.zone.values
        for k in ('obs_gi','ra','dec'):f.loc[keep,k]=g[k].values
        for ax in 'en':
            f.loc[keep,'base'+ax]=f.loc[keep,'dm_'+ax]
            f.loc[keep,'adopted_'+ax]=g['pm_'+ax].values
            f.loc[keep,'master_'+ax]=g['se_'+ax].values
            f.loc[keep,'dm_'+ax]=g['pm_'+ax].values-f.loc[keep,'other_'+ax].values
            f.loc[keep,'new'+ax]=f.loc[keep,'dm_'+ax]
        out[name]=f
        results=[]
        for lo in [21,22,23]:
            a=f.loc[f.r.between(lo,min(lo+1,23.5),inclusive='left')]
            s=a.loc[a.matched&a.zone.eq(3)&a['mode'].str.startswith('joint',na=False)].copy()
            s['cell']=(np.floor(s.ra%360/30)*10+np.floor((90+s.dec)/20)).astype(int)
            results.append(dict(mag=lo,all_parent=uncertainty(a),main_n=len(s),
                trends=trends(s,['base','new']),base=science_stats(s.basee,s.basen),
                adopted=science_stats(s.newe,s.newn),main_errors=uncertainty(s) if len(s) else None))
        mag[name]=results
    analyse(b,out,w)
    save_json(w/'stellar.json',clean(mag))

def frozen_recheck(w,states):
    # This is the same frozen control read through the final signed state,
    # including objects with no eligible chromatic term. It is not a new split.
    from .unified_validate_v212 import compare
    from .chromatic_endpoints_v29 import endpoint
    path=w/'private_result.parquet'
    assert digest(path)==read_summary(w/'paired.json')['sha']
    a=pd.read_parquet(path)
    z=states.set_index('external').loc[a.physical_id]
    assert len(a)==len(z) and (a['mode'].values==z['mode'].values).all()
    d=np.column_stack([z['pm_'+ax].values-a['trial'+ax].values for ax in 'en'])
    for ax in 'en':
        a['trial'+ax]=z['pm_'+ax].values
        a['se_'+ax]=z['se_'+ax].values
    q=a[a.zone.eq(3)&a.early&a.late&a.refmag.between(21,23.5,inclusive='left')].reset_index(drop=True)
    val=compare(q)
    assert val['n']==read_summary(w/'endpoint.json')['joint']['n']
    e=endpoint(q,'trial',36)
    e.pop('passed',None)
    return dict(frozen=val,with_no_direct=compare(q[~q.ok]),registered_field=e,
        by_mode={k:compare(g) for k,g in a.groupby('mode')},
        prediction_to_final=np.percentile(np.linalg.norm(d,axis=1),[50,95,99,100]),
        boundary_changes=int((a.zone.values!=z.zone.values).sum()))

def qso(b):
    w=b/'v2.12'
    p=b/'v2.9/adopted/v2.8/adoption/science/private_spectra.parquet'
    assert digest(p)==read_summary(b/'v2.11/pairs.json')['spectra']
    x=pd.read_parquet(p)
    x=x[x.valid&np.isfinite(x.pm_e+x.pm_n)].copy()
    assert x.q.is_unique and x.external.is_unique
    with open_sample(b) as db:
        db.register('sample_ids',x[['external']])
        y=db.sql("""select physical_id as external,pm_e,pm_n,mode,zone,sdss_runs>0 as early,nsc_member as late,
           se_e,se_n,dominant_group,ra,"dec",obs_gi,pointlike,n_k,n_l,n_m,span_years,nsc_nights,component
           from states semi join sample_ids on physical_id=external""").df()
    assert len(y)==len(x)
    proof=frozen_recheck(w,y)
    print('final confirmation',proof['frozen']['field'],flush=True)
    f=x[['q','external','r','mode','pm_e','pm_n','xiao_pm_e','xiao_pm_n','nsc_pm_e','nsc_pm_n']].rename(
        columns={'pm_e':'basee','pm_n':'basen','mode':'prior_mode'})
    f=f.merge(y,on='external',validate='one_to_one')
    assert f['mode'].eq(f.prior_mode).all()
    f['status']='finite'
    f['cell']=(np.floor(f.ra%360/30)*10+np.floor((90+f.dec)/20)).astype(int)
    f['triale']=f.pm_e;f['trialn']=f.pm_n
    rows=[];maps={}
    for name,paired in subsets(f).items():
        for mode,g in paired.groupby('mode'):
            for iv,pair in g.groupby(pd.cut(g.r,PAIRED_R_EDGES,right=False),observed=True):
                rows.append(dict(mode=mode,comparison=name,mag=iv.left,
                    ours=science_stats(pair.pm_e,pair.pm_n),before=science_stats(pair.basee,pair.basen),
                    external=science_stats(pair[name+'_pm_e'],pair[name+'_pm_n'])))
        h=paired[paired.r.between(21,23.5,inclusive='left')]
        layers={'multi':h[h['mode']=='joint_multi_epoch']} if name=='xiao' else {
            'joint':h[h['mode'].str.startswith('joint')],'nsc_only':h[h['mode']=='nsc_only']}
        for label,pair in layers.items():maps[name+'_'+label]=sky(pair,64,['pm',name+'_pm'])
    main=f[f.zone.eq(3)&f.early&f.late]
    multi=main[main['mode'].eq('joint_multi_epoch')&main.r.between(20,23.5,inclusive='left')]
    histograms=[hist(multi,'r','pm_'+ax,np.linspace(20,23.5,71),np.arange(-40,41)) for ax in 'en']
    extra=[]
    for mode,g in f[f.zone.isin([1,3])].groupby('mode'):
        for lo in [21,22,23]:
            a=g[g.r.between(lo,min(23.5,lo+1),inclusive='left')]
            if not len(a):continue
            extra.append(dict(mode=mode,mag=lo,n=len(a),trends=trends(a,['base','trial']),
               base=science_stats(a.basee,a.basen),adopted=science_stats(a.pm_e,a.pm_n),
               cover=(abs(a[['pm_e','pm_n']].to_numpy())<=a[['se_e','se_n']].to_numpy()).mean(0),
               applied=[int(a[t].gt(0).sum()) for t in ['n_k','n_l','n_m']]))
    save_json(w/'pairs.json',clean(dict(rows=rows,spectra=digest(p),n=len(f),joint=len(main),by_mode=extra,confirmation=proof)))
    save_json(w/'sky.json',maps)
    curves={}
    for x,edges in [('r',np.linspace(20.,23.5,29)),('obs_gi',np.linspace(-1,4,41))]:
        curves[x]={}
        for axis in 'en':
            for var in ['base'+axis,'pm_'+axis]:
                curves[x][var]=hist(multi,x,var,edges,np.arange(-40.,41.))
    save_json(w/'support.json',dict(qso=histograms,curves=curves))
    print('spectra',len(f),len(main),flush=True)
    save_json(w/'maps.json',dict(joint=[sky(main,n) for n in (64,128)],
        before_after=sky(multi.rename(columns={'basee':'old_e','basen':'old_n'}),64,['old','pm'])))

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    b=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    for arg in sys.argv[1:]:globals()[arg](b)
