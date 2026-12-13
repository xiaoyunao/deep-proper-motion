"""Release the unchanged adopted master with signed footprint and trial companions."""
from pathlib import Path
import os
from .chromatic_stage_v29 import open_master as previous
from .closure_sample_v210 import BASE
from .io import digest,read_summary,save_json

def attach(b,meta):
    w=b/'v2.10'
    assert digest(b/'v2.9/release.json')==BASE==meta['parent']
    assert digest(w/'scope/scope.json')==meta['scope']
    assert digest(w/'decision.json')==meta['decision']
    inputs=read_summary(w/'scope/scope.json')['parts']
    assert len(inputs)==33
    paths=[]
    for name,sha in inputs.items():
        f=w/'scope'/name
        assert read_summary(f.with_suffix('.json'))['sha']==sha and f.is_file()
        paths.append(str(f))
    db=previous(b)
    db.read_parquet(paths).create_view('scan_geometry')
    db.read_parquet(str(w/'private_applicability.parquet')).create_view('confirmation_support')
    db.execute('ALTER VIEW master RENAME TO adopted_ground')
    db.execute("""CREATE TEMP VIEW master AS SELECT g.*,s.zone AS scan_zone,
       (s.zone & 1)>0 AS registered_position,(s.zone & 2)>0 AS sdss_scan,
       s.zone=3 AS main_sky,s.zone=3 AND starts_with(g.mode,'joint') AS main_joint,
       g.status='finite' AND g.sdss_runs>0 AS fitted_sdss,
       g.status='finite' AND s.nsc_member AS fitted_nsc,
       g.status='finite' AND g.span_years<1/365.25 AS subday,
       g.status='finite' AND (s.zone & 1)=0 AS outside_registered_epoch,
       coalesce(a.state,'not_tested') AS confirmation_colour_support,
       a.usable AS confirmation_visits,a.n AS confirmation_total
       FROM adopted_ground g JOIN scan_geometry s USING(physical_id)
       LEFT JOIN (SELECT physical_id,count(*) AS n,sum(supported::int) AS usable,
           CASE WHEN bool_and(supported) THEN 'supported'
                WHEN bool_or(supported) THEN 'partial'
                WHEN bool_or(p11 IS NOT NULL) THEN 'outside_domain'
                ELSE 'missing_colour_or_uncertainty' END AS state
           FROM confirmation_support GROUP BY physical_id) a USING(physical_id)""")
    return db

def open_master(base):
    b=Path(base)
    w=b/'v2.10'
    meta=read_summary(w/'release.json')
    assert meta['adoption']=='C0' and digest(w/'private_applicability.parquet')==meta['statuses']
    return attach(b,meta)

def run(b):
    w=b/'v2.10'
    result=read_summary(w/'decision.json')
    if result['paired_pass']:
        raise ValueError('A passing trial requires the conditional production stage')
    graph=read_summary(w/'response.json')
    assert result['graph']==digest(w/'response.json')
    selection=read_summary(w/'selection.json')
    assert result['paired']['selection']==digest(w/'selection.json')
    assert result['paired']['statuses']==digest(w/'private_applicability.parquet')
    assert selection['ticket']['fits']==digest(w/'models.json')
    parts=read_summary(w/'scope/scope.json')
    assert digest(w/'scope/scope.json')==read_summary(w/'lineage.json')['scope']
    assert all(digest(w/'scope'/p)==v for p,v in parts['parts'].items())
    files=['response','selection','diagnostics','paired','models','panels','confirmation',
           'pairs','qmaps','gmaps','stars','lineage','exclusions','early','fixed','free','combined','galaxy']
    meta=dict(version='2.10',parent=BASE,adoption='C0',decision=digest(w/'decision.json'),reference=graph['reference'],
         scope=digest(w/'scope/scope.json'),statuses=result['paired']['statuses'],
         dependencies={s:digest(w/(s+'.json')) for s in files},access='deep_pm.closure_release_v210.open_master',
         code=digest(Path(__file__)),protocol=digest(Path('docs/chromatic_protocol_v210.md')),
         change_counts=dict(identity=0,pm=0,adopted_coefficients=0,amendments=0))
    with attach(b,meta) as db:
        db.execute('SET threads=48')
        db.execute("SET memory_limit='220GB'")
        db.execute("SET temp_directory=?",[os.environ['TMPDIR']])
        # Validate the full owner projection separately from the interactive
        # query to avoid building two simultaneous 900M-key hash tables.
        count=db.sql("""SELECT count(*),count(DISTINCT physical_id),
            count(*) FILTER(WHERE status='finite'),
            count(*) FILTER(WHERE zone=3),count(*) FILTER(WHERE zone=3 AND starts_with(mode,'joint')),
            count(*) FILTER(WHERE r>=23.5 OR zone NOT BETWEEN 0 AND 3 OR
                (status='finite' AND (se_e IS NULL OR se_n IS NULL OR NOT isfinite(se_e+se_n))))
            FROM scan_geometry""").fetchone()
        print('readback',count,flush=True)
        assert count==(902921192,902921192,518647598,739718236,270734238,0)
        meta['readback']=dict(zip(['rows','unique','finite','inside','joint','violations'],count))
        db.execute("""CREATE TEMP TABLE check_trial AS SELECT physical_id FROM confirmation_support GROUP BY 1""")
        verified=db.sql("""SELECT count(*) FROM scan_geometry SEMI JOIN check_trial USING(physical_id)
                     WHERE starts_with(mode,'joint')""").fetchone()[0]
        assert verified==result['paired']['n']
        meta['readback']['tested']=verified
        sample=db.sql("""SELECT count(*),count(*) FILTER(WHERE pmra IS DISTINCT FROM pm_e OR pmdec IS DISTINCT FROM pm_n
            OR (r IS NOT NULL AND r>=23.5) OR adopted_position_model<>'C0' OR scan_zone IS NULL
            OR confirmation_colour_support<>'not_tested')
            FROM master WHERE key_id BETWEEN -12 AND -1""").fetchone()
        assert sample==(12,0)
        meta['readback']['amended_probe']=sample
    save_json(w/'release.json',meta)

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
