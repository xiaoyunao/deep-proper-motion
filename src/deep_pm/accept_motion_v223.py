"""Re-score held DR3 opportunities and signed negative controls against the frozen J release.

No new searches. Ownership comes from the archived detection edges and amendments.
Identifiers, trial-level data and trajectory audit records remain in private storage.
"""
from hashlib import sha256
from pathlib import Path
import argparse
import os

import duckdb
import numpy as np
import pandas as pd

from .io import digest, read_summary, save_json

SPEED = [50, 100, 300, 1000, 2000]
BANDS = ['50–100', '100–300', '300–1000', '1000–2000']
TRIALS = ('actual', 'shifted', 'incoherent')


def validate(condition, label):
    if not condition:
        raise ValueError(label)


def literal(path):
    return "'" + str(path).replace("'", "''") + "'"


def proportion(k, n):
    k, n = int(k), int(n)
    validate(0 <= k <= n, 'binomial counts')
    if not n:
        return dict(k=k, n=n, rate=None, interval=None)
    z = 1.959963984540054
    p = k / n
    v = z * np.sqrt(k * (1-p) + z*z/4)
    c = k + z*z/2
    return dict(k=k, n=n, rate=p, interval=[max(0., (c-v)/(n+z*z)), min(1., (c+v)/(n+z*z))])


def signed_inputs(base):
    root = base/'v2.9'
    path = root/'adopted/v2.8/adoption'
    science = path/'science'
    rel = read_summary(root/'release.json')
    native = read_summary(science/'native.json')
    opp = read_summary(root/'opportunities.json')
    evidence = base/'v2.8/motion-evidence'
    files = {
        'native': (science/'native.json', rel['native_opportunities']),
        'diagnostic': (science/'held_motion.json', native['held']),
        'opportunity': (root/'opportunities.json', native['opportunity']),
        'eligible': (root/'private_eligible.parquet', opp['sha']),
        'original': (base/'v2.8/adoption/science/private_held_dr3.parquet', opp['baseline']),
        'controls': (science/'control_rates.json', rel['controls']),
        'amendments': (path/'amendments.duckdb', rel['amendment_database']),
        'held': (science/'private_held_dr3.parquet', None),
        'evidence': (evidence/'evidence.duckdb', None),
        'release': (base/'v2.12/release.json', '83bcffaa47fc3a3d709cdef079d667d6f3b52e6932fe8413bec2f8b23810758b'),
    }
    sig = {k: digest(p) for k, (p, _) in files.items()}
    for k, (_, expected) in files.items():
        validate(expected is None or sig[k] == expected, 'signed ' + k)
    return {k: p for k, (p, _) in files.items()}, sig


def rank_members(db):
    # Same separation and tie-break as motion_truth_v28, separately for the two null routes.
    db.execute("""CREATE TEMP TABLE unique_visit AS
      WITH selected AS (
        SELECT seed,trial,observation_time,survey,instrument,exposure_id,detection_id AS id,chi2_pred,
          lead(chi2_pred) OVER w AS runner,row_number() OVER w AS rk
        FROM ev.edges WHERE route='gaia_holdout'
        WINDOW w AS (PARTITION BY seed,trial,survey,exposure_id ORDER BY chi2_pred,detection_id)
      )
      SELECT seed,trial,s.id,survey,instrument,exposure_id,observation_time,chi2_pred,
        floor(2000+(observation_time-51544.5)/365.25) AS yr,
        coalesce(a.physical_id,o.physical_id) AS winner
      FROM selected s LEFT JOIN ev.owners o USING(id)
      LEFT JOIN amended.adopted_members a USING(id)
      WHERE rk=1 AND (runner IS NULL OR runner-chi2_pred>=9)""")
    db.execute("""CREATE TEMP TABLE hit AS
      WITH pool AS (
        SELECT seed,trial,count(*) AS possible_hits,count(DISTINCT yr) AS years,
          count(DISTINCT survey) AS surveys,
          count(DISTINCT exposure_id) FILTER (WHERE survey='SDSS') AS scans,
          arg_min(exposure_id,observation_time) FILTER (WHERE survey='SDSS') AS first_run,
          max(observation_time) FILTER (WHERE survey='NSC') AS late_mjd,
          arg_max(instrument,observation_time) FILTER (WHERE survey='NSC') AS late_instrument
        FROM unique_visit GROUP BY seed,trial
      ), member AS (
        SELECT seed,trial,winner AS ground_id,count(DISTINCT id) AS hits,
          count(DISTINCT yr) AS years_found,count(DISTINCT survey) AS surveys_found
        FROM unique_visit WHERE winner IS NOT NULL GROUP BY seed,trial,winner
      ), best AS (
        SELECT *,lead(hits) OVER w AS second,row_number() OVER w AS rk FROM member
        WINDOW w AS (PARTITION BY seed,trial ORDER BY hits DESC,ground_id)
      )
      SELECT p.*,b.ground_id,b.hits,b.years_found,b.surveys_found,b.second
      FROM pool p LEFT JOIN best b ON b.seed=p.seed AND b.trial=p.trial AND b.rk=1""")
    return db.sql("SELECT * FROM hit").df()


def opportunity(files, hit):
    eligible = pd.read_parquet(files['eligible'])
    if 'physical_id' in eligible:
        eligible = eligible.set_index('physical_id')
    native = (eligible.opportunity & eligible.n.ge(4) & eligible.surveys.eq(2)
              & eligible.comps.eq(1) & eligible.years.ge(3))
    validate(native.equals(eligible.native) or (native == eligible.native).all(), 'native opportunity')
    held = pd.read_parquet(files['held'])
    parents = [p.set_index('physical_id', verify_integrity=True).sort_index() for _, p in held.groupby('stage')]
    validate(len(parents) == 2 and parents[0].index.equals(parents[1].index), 'two historical stages')
    a = held.loc[held.stage.eq('adopted')].set_index('physical_id', verify_integrity=True)
    validate(eligible.index.is_unique and a.index.sort_values().equals(eligible.index.sort_values()), 'physical identity')
    for col in ['opportunity', 'possible_hits']:
        validate((eligible[col].reindex(a.index) == a[col]).all(), col)
    # The exact archived adopted rank is the original readout criterion, not a native subset rank.
    v = hit.loc[hit.trial.eq('actual')].set_index('seed', verify_integrity=True)
    # search_motion_v28 uses the buffered Gaia cache. motion_opportunities_v28
    # freezes only in-box coordinates; motion_truth_v28 left-joins from those.
    print('held replay: registered, with hits, outside registered',
          len(a),int(a.index.isin(v.index).sum()),int((~v.index.isin(a.index)).sum()),flush=True)
    v = v.reindex(a.index)
    for col in ['possible_hits', 'years', 'surveys', 'hits', 'second', 'years_found', 'surveys_found']:
        delta=a[col].fillna(0).to_numpy()!=v[col].fillna(0).to_numpy()
        validate(not delta.any(), 'hit replay '+col+' mismatches '+str(delta.sum()))
    validate((v.ground_id.fillna('') == a.ground_id.fillna('')).all(), 'winner')
    a['native'] = native.reindex(a.index)
    a['pre'] = held.loc[held.stage.eq('old')].set_index('physical_id').recovered.reindex(a.index)
    a['old'] = a.recovered
    a['control'] = pd.util.hash_pandas_object(a.index, index=False).to_numpy() % 16 == 0
    a['band'] = pd.cut(a.speed, [*SPEED[:-1], 2000.0001], labels=BANDS, right=False)
    validate(a.band.notna().all(), 'speed bins')
    validate(a.index.str.startswith('DR3:').all() and a.index.to_series().str[4:].astype('int64').mod(7).lt(3).all(), 'held DR3 identity parity')
    verify = read_summary(files['native'])['rows']
    for stage, col in [('adopted', 'old'), ('old', 'pre')]:
        for scope in ('opportunity', 'native'):
            expected = [s['recovery'] for s in verify if s['stage']==stage and s['condition']==scope and s['dimension']=='speed_bin']
            actual = a.loc[a[scope]].groupby('band', observed=False)[col].agg(['sum','size'])
            validate([[d['k'],d['n']] for d in expected] == actual.values.tolist(), 'historical speed closure')
    return a


def structure(f):
    return (f.surveys.eq(2) & f.years.ge(3) & f.hits.ge(.8*f.possible_hits)
            & f.hits.gt(f.second.fillna(0)) & f.surveys_found.eq(2) & f.years_found.ge(3)).fillna(False)


def classify(f):
    # Keep missing, unowned and undetermined rows in their original denominators.
    ok = structure(f)
    f['tolerance'] = np.maximum(10., .15*f.speed)
    f['error'] = np.hypot(f.j_e-f.pm_e, f.j_n-f.pm_n)
    f['finite'] = f.status.eq('finite').fillna(False) & np.isfinite(f.error)
    f['available'] = ok & f.finite
    f['joint'] = f.available & f.main_joint.eq(True)
    f['pass_J'] = f.available & (f.error <= f.tolerance)
    f['pass_high'] = f.pass_J & f.high_quality.eq(True)
    f['reason'] = np.select([np.asarray(x.fillna(False), dtype=bool) for x in (
        ~(f.surveys.eq(2) & f.years.ge(3)),f.ground_id.isna(),f.hits.lt(.8*f.possible_hits),
        f.hits.le(f.second.fillna(0)),f.surveys_found.ne(2) | f.years_found.lt(3),
        f.status.isna(),~f.finite,~f.pass_J,~f.high_quality.eq(True))],
        ['not_searchable','no_owner','below_80','tie','inadequate_member_support',
         'owner_absent','not_finite','vector','quality_exit'],default='recommended')
    return f


def states(db, path, *, registered=False):
    db.read_parquet(path).create_view('catalogue')
    # String keys are kept intact; no conversion of large integer IDs via float64.
    scope=' SEMI JOIN frozen_dr3 USING(seed)' if registered else ''
    db.execute('CREATE TEMP TABLE wanted AS SELECT DISTINCT ground_id FROM hit'+scope+' WHERE ground_id IS NOT NULL')
    q = db.sql("""SELECT c.physical_id AS ground_id, c.key_id<0 AS revised, c.status,
       c.pm_e AS j_e,c.pm_n AS j_n,c.main_joint,c.high_quality,c.competition
       FROM catalogue c SEMI JOIN wanted w ON w.ground_id=c.physical_id""").df()
    validate(q.ground_id.is_unique, 'ambiguous J identity')
    lineage = db.sql("""SELECT r.physical_id AS ground_id,
            list_contains(r.lineage,'route:gaia_seed') AS assisted,
            len(list_filter(r.lineage,x->starts_with(x,'route:') AND x<>'route:gaia_seed'))>0 AS ground_seed
            FROM amended.rows r SEMI JOIN wanted w ON w.ground_id=r.physical_id""").df()
    q = q.merge(lineage, on='ground_id', how='left', validate='one_to_one')
    validate((q.revised == q.assisted.notna()).all(), 'negative key versus revision')
    q['route'] = np.select([x.fillna(False).to_numpy(bool) for x in (
                            q.assisted.eq(True) & q.ground_seed.eq(True), q.assisted.eq(True),
                            q.ground_seed.eq(True), q.revised.eq(False))],
                           ['mixed','assisted','ground','ordinary'],default='unclassified')
    return q

def movement(f):
    from scipy.stats import t
    distinct = f.loc[f.pass_J, 'ground_id'].nunique()
    out = dict(n=len(f), pre=int(f.pre.sum()), old=int(f.old.sum()),
               formal=int(f.available.sum()), joint=int(f.joint.sum()),
               j=proportion(f.pass_J.sum(),len(f)), high=proportion(f.pass_high.sum(),len(f)),
               distinct=int(distinct), competing=int(f.competition.eq(True).sum()),
               bad_tail=int(f.error.gt(20).sum()),
               transition=np.bincount(2*f.old.astype(int)+f.pass_J.astype(int), minlength=4).reshape(2,2))
    out['revised_pass'] = int((f.pass_J & f.revised.eq(True)).sum())
    out['routes_high'] = f.loc[f.pass_high,'route'].value_counts().to_dict()
    out['speed_cuts'] = np.histogram(np.hypot(f.j_e[f.available],f.j_n[f.available]),[0,50,100,300,1000,2000.0001,np.inf])[0]
    out['lost_by_neighbour'] = int((f.pass_J & f.competition.eq(True)).sum())
    out['reasons'] = f.reason.value_counts().to_dict()
    out['routes_pass'] = f.loc[f.pass_J,'route'].value_counts().to_dict()
    out['routes_available'] = f.loc[f.available,'route'].value_counts().to_dict()
    out['loss'] = f.loc[f.old & ~f.pass_J,'reason'].value_counts().to_dict()
    out['gain'] = int((~f.old & f.pass_J).sum())
    grouped={'rate':[], 'paired':[]}
    for group in ('sky','first_run','late_night'):
        g = f.groupby(group, observed=True).agg(k=('pass_J','sum'),prior=('old','sum'),n=('old','size'))
        k, n = g.k.astype(float), g.n.astype(float)
        valid = len(n)>=5 and n.max()<len(f) and n.sum()==len(f)
        out[group] = dict(groups=len(n),covered=int(n.sum()),ratio_deleted=None)
        if valid:
            theta = (k.sum()-k)/(n.sum()-n)
            out[group]['ratio_deleted'] = [theta.min(),theta.max()]
            out[group]['effective']=float(n.sum()**2/(n*n).sum())
            for name,v in [('rate',k),('paired',k-g.prior.astype(float))]:
                point=v.sum()/n.sum()
                leave=(v.sum()-v)/(n.sum()-n)
                if leave.max()==leave.min():
                    continue
                width=t.ppf(.975,len(n)-1)*np.sqrt(len(n)-1)*leave.std(ddof=0)
                ci=[point-width,point+width]
                out[group][name+'_95']=ci
                grouped[name].append(ci)
    for name,v in grouped.items():
        if len(v)==3:
            out[name+'_envelope_95']=[min(x[0] for x in v),max(x[1] for x in v)]
    return out


def tabulate(f):
    import healpy as hp
    from .unified_selection_v27 import observing_night
    f['sky']=hp.ang2pix(16,f.ra_deg.to_numpy(),f.dec_deg.to_numpy(),lonlat=True)
    # Use real visits even when none of their members solved. Never condition
    # opportunity recovery denominators on the recovered fitted sources.
    f['late_night']=pd.Series(index=f.index,dtype='string')
    use=f.late_mjd.notna() & f.late_instrument.notna()
    if use.any():
        z=f.loc[use,['late_mjd','late_instrument']].rename(columns=dict(
            late_mjd='observation_time',late_instrument='instrument'))
        f.loc[use,'late_night']=observing_night(z.assign(survey='NSC',exposure_id=''))
    f['quadrant'] = pd.cut(f.ra_deg%360,[0,90,180,270,360],right=False)
    f['scan'] = np.where(f.scans.eq(1),'one',np.where(f.scans.gt(1),'multi','none'))
    f['G'] = pd.cut(f.phot_g_mean_mag,[-np.inf,16,18,20],right=False)
    f['span_bin'] = pd.cut(f.span,[0,5,10,15,20,np.inf],right=False)
    f['density'] = pd.cut(f.density,[0,30000,60000,100000,np.inf],right=False)
    totals, rows, strata = {}, [], []
    for key, sub in [('all',f),('opportunity',f[f.opportunity]),('native',f[f.native])]:
        totals[key] = movement(sub)
        for label, p in sub.groupby('band',observed=True):
            rows.append(dict(parent=key,speed=label,**movement(p)))
        if key=='all':
            continue
        for name in ('G','density','span_bin','scan','quadrant'):
            bins = sub[name].astype('string').fillna('NA')
            for (speed,label), p in sub.groupby(['band',bins],observed=True):
                strata.append(dict(parent=key,dimension=name,label=str(label),speed=speed,
                                  j=proportion(p.pass_J.sum(),len(p)),high=proportion(p.pass_high.sum(),len(p))))
    fine=[]
    for key,sub in [('speed',f),('G',f.loc[f.opportunity])]:
        if key=='speed':
            b=[50,55,60,65,70,75,80,90,100,115,130,150,180,220,260,300,400,500,750,1000,2000.0001]
            by=[('all',sub), ('one',sub[sub.scan=='one']), ('multi',sub[sub.scan=='multi'])]
            var='speed'
        else:
            b=[0,*np.arange(12.,20.1,.5)]
            by=list(sub.groupby('band',observed=True))
            var='phot_g_mean_mag'
        for split,p in by:
            for j,q in p.groupby(pd.cut(p[var],b,right=False,labels=False),observed=True):
                fine.append(dict(axis=key,split=split,left=b[j],right=b[j+1],
                        all=proportion(q.pass_J.sum(),len(q)),
                        search=proportion(q.pass_J.sum(),q.opportunity.sum()),
                        high=proportion(q.pass_high.sum(),q.opportunity.sum())))
    return dict(totals=totals,speed=rows,strata=strata,curves=fine)


def score(held,hit,J,trial):
    t = held if trial=='actual' else held.loc[held.control]
    keys = ['speed','band','pm_e','pm_n','native','opportunity','phot_g_mean_mag',
            'ra_deg','dec_deg','density','span','pre','old','pm_difference']
    matched = hit.loc[hit.trial.eq(trial)&hit.seed.isin(held.index)].set_index('seed', verify_integrity=True)
    validate(matched.index.isin(t.index).all(), 'hash population '+trial+' mismatches '+
             str((~matched.index.isin(t.index)).sum()))
    t = t[keys].join(matched)
    for col in ('surveys','years','possible_hits','scans'):
        t[col] = t[col].fillna(0)
    t = t.join(J.set_index('ground_id',verify_integrity=True),on='ground_id')
    t = classify(t)
    t['trial_search'] = t.surveys.eq(2) & t.years.ge(3)
    if trial=='actual':
        validate((t.trial_search==t.opportunity).all(), 'historic searchable')
        validate((t.old==(structure(t)&(t.pm_difference<=t.tolerance))).all(), 'historic vector')
    return t


def control(f):
    out=[]
    for name,z in [('sample',f),('original_opp',f[f.opportunity]),('original_native',f[f.native]),
                   ('null_opp',f[f.trial_search])]:
        for band,q in list(z.groupby('band',observed=True))+[('all',z)]:
            out.append(dict(scope=name,band=band,n=len(q),available=int(q.available.sum()),
                            j=proportion(q.pass_J.sum(),len(q)),high=proportion(q.pass_high.sum(),len(q))))
    return out


def trajectory_audit(f,db,root):
    chosen = f.loc[f.opportunity].copy()
    # Independent, disjoint strata. Potential contamination is not confirmed contamination.
    flags = (chosen.competition.eq(True) | chosen.second.gt(0) |
             (chosen.finite & chosen.error.gt(20)) | (chosen.speed*chosen.span>=10000))
    chosen['case'] = np.where(flags.fillna(False),'inspect',np.where(chosen.pass_J,'pass','fail'))
    chosen['rank_hash'] = [sha256(('v223-motion:'+str(x)).encode()).hexdigest() for x in chosen.index]
    audit = chosen.sort_values('rank_hash').groupby('case').head(16).copy()
    audit['pool'] = audit.case.map(chosen.case.value_counts())
    audit['weight'] = audit.pool / audit.groupby('case').case.transform('size')
    tmp = audit.reset_index()[['physical_id','ground_id']]
    db.register('audit_ids',tmp)
    evidence = db.sql("""SELECT u.*,winner=a.ground_id AS in_best FROM unique_visit u JOIN audit_ids a
          ON a.physical_id=u.seed WHERE trial='actual' ORDER BY seed,observation_time,id""").df()
    check = evidence.groupby('seed').agg(observed=('id','size'), distinct=('id','nunique'),
         owner_count=('winner','nunique'),best_count=('in_best','sum'))
    audit = audit.join(check)
    validate((audit.observed==audit.possible_hits).all() and (audit.distinct==audit.observed).all()
             and (audit.best_count==audit.hits.fillna(0)).all(),'sample trajectories')
    audit['review'] = np.select([x.fillna(False).to_numpy(bool) for x in (
                                 audit.owner_count.gt(1),audit.owner_count.eq(0),
                                 audit.competition.eq(True),audit.pass_J)],
                                ['fragmented','unassigned','competition','passes'],default='unresolved')
    out=[]
    for name,p in audit.groupby('case'):
        out.append(dict(case=name,n=len(p),pool=int(p.pool.iat[0]),weight=float(p.weight.iat[0]),
                        visits=int(p.observed.sum()),review=p.review.value_counts().to_dict(),
                        passes=int(p.pass_J.sum()),extreme=int((p.speed*p.span>=10000).sum()),
                        vector_tail=int(p.error.gt(20).sum())))
    audit.to_parquet(root/'private_motion_audit.parquet',compression='zstd')
    evidence.to_parquet(root/'private_motion_visits.parquet',index=False,compression='zstd')
    return out


def run(base, path):
    root=base/'v2.23'
    files,signature=signed_inputs(base)
    print('signed HPM inputs',flush=True)
    with duckdb.connect() as db:
        db.execute("SET threads=16")
        db.execute("SET memory_limit='32GB'")
        db.execute("SET preserve_insertion_order=false")
        db.execute('SET temp_directory=?',[os.environ['TMPDIR']])
        db.execute("SET max_temp_directory_size='24GiB'")
        for table,src in [('ev','evidence'),('amended','amendments')]:
            db.execute('ATTACH '+literal(files[src])+' AS '+table+' (READ_ONLY)')
        hit=rank_members(db)
        print('ranked held trials',len(hit),flush=True)
        held=opportunity(files,hit)
        print('reproduced held denominator',len(held),flush=True)
        outside=hit.loc[~hit.seed.isin(held.index),'trial'].value_counts().to_dict()
        print('out-of-box trial ranks',outside,flush=True)
        db.register('frozen_dr3',pd.DataFrame({'seed':held.index}))
        rows=states(db,path,registered=True)
        print('read J',len(rows),flush=True)
        f=score(held,hit,rows,'actual')
        negative={trial:control(score(held,hit,rows,trial)) for trial in TRIALS[1:]}
        audit=trajectory_audit(f,db,root)
        x=db.sql("""SELECT count(*),count(DISTINCT id),count(*) FILTER(WHERE shared)
                    FROM (SELECT id,count(*) OVER (PARTITION BY id)>1 AS shared
                    FROM unique_visit SEMI JOIN frozen_dr3 USING(seed) WHERE trial='actual')""").fetchone()
        result=tabulate(f)
        result.update(audit=audit,negative=negative,buffer_only=outside,ownership=dict(hits=x[0],distinct_detection=x[1],
            repeated_claims=x[2]),code=digest(Path(__file__)),signed=signature,
            opportunity='v2.9/adopted held DR3; same runner delta chi² >=9; stored hits, DR3 parity and old success verified',
            seed='SHA-256 v223-motion: plus held ID; ascending first 16 per case',
            null_sampling=1/16,fields='DR3 RING 16; earliest SDSS run; latest NSC site-night on searchable visits')
        # Strip categorical summaries before storing primitive private columns.
        p=root/'private_motion.parquet'
        f[['ground_id','speed','old','pass_J','pass_high','reason','route','opportunity','native',
           'error','tolerance','possible_hits','hits','second','scans','first_run','late_mjd','late_night']].to_parquet(
            p,compression='zstd')
        result['private_sha']={k:digest(root/('private_motion'+k+'.parquet')) for k in ['','_audit','_visits']}
        save_json(root/'receipts/motion.json',result)
        print('finished motion',result['totals']['opportunity']['j'],flush=True)


if __name__=='__main__':
    if not os.environ.get('SLURM_JOB_ID'):
        raise SystemExit('Use allocated NERSC CPU resources')
    os.umask(0o077)
    base=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    parser=argparse.ArgumentParser()
    parser.add_argument('--states',default=str(base/'v2.23/index/*.parquet'))
    run(base,parser.parse_args().states)
