"""One adopted entry. Rebind only verified unchanged C0 and owner partitions."""
from pathlib import Path
import os
from concurrent.futures import ThreadPoolExecutor
from .io import digest,read_summary,save_json
from .final_model_v211 import PARENT,checked
from .closure_release_v210 import open_master as open_parent

def attach(b,meta):
    w=b/'v2.11'
    parent=checked(b)
    assert meta['parent']==PARENT and parent['reference']==meta['reference']
    assert parent['adoption']==meta['adoption']=='C0'
    for k in ['decision','endpoint','paired','response','models','selection']:
        assert digest(w/(k+'.json'))==meta['dependencies'][k]
    assert not read_summary(w/'decision.json')['accepted']
    p=w/'private_applicability.parquet'
    assert digest(p)==meta['support']
    db=open_parent(b)
    db.read_parquet(str(p)).create_view('tested_visits_211')
    db.execute('ALTER VIEW master RENAME TO parent_210')
    # Previous confirmation flags are retained as explicitly historical fields.
    db.execute("""CREATE TEMP VIEW master AS
      SELECT m.* EXCLUDE(confirmation_colour_support,confirmation_visits,confirmation_total),
        m.confirmation_colour_support AS v210_colour_support,
        m.confirmation_visits AS v210_visits,m.confirmation_total AS v210_total,
        coalesce(t.state,'not_tested') AS confirmation_colour_support,
        t.visits AS confirmation_visits,t.total AS confirmation_total,
        '2.11' AS catalogue_version, false AS extra_dcr_applied
      FROM parent_210 m LEFT JOIN (SELECT physical_id,count(*) AS total,
        sum(supported::int) AS visits,CASE WHEN bool_and(supported) THEN 'supported'
        WHEN bool_or(supported) THEN 'partial'
        WHEN bool_or(p11 IS NOT NULL) THEN 'outside_domain'
        ELSE 'missing_colour_or_uncertainty' END AS state
        FROM tested_visits_211 GROUP BY physical_id) t USING(physical_id)""")
    return db

def open_master(base):
    base=Path(base)
    return attach(base,read_summary(base/'v2.11/release.json'))

def run(b):
    w=b/'v2.11'
    parent=checked(b)
    required='decision endpoint paired response models selection core band joint confirmation external external_inputs pairs sky'.split()
    deps={k:digest(w/(k+'.json')) for k in required}
    decision=read_summary(w/'decision.json')
    assert decision['choice']=='C0' and not decision['accepted']
    assert decision['endpoint']==deps['endpoint']
    assert read_summary(w/'endpoint.json')['paired']==deps['paired']
    paired=read_summary(w/'paired.json')
    assert paired['selection']==deps['selection']
    assert digest(w/'private_result.parquet')==paired['sha']
    assert read_summary(w/'selection.json')['models']==deps['models']
    assert read_summary(w/'selection.json')['protocol']==digest(Path('docs/protocol_v211.md'))
    assert read_summary(w/'response.json')['reference']==parent['reference']
    part=b/'v2.10/scope'
    assert digest(part/'scope.json')==parent['scope']==read_summary(w/'pairs.json')['scope']
    parts=read_summary(part/'scope.json')['parts']
    with ThreadPoolExecutor(max_workers=6) as pool:
        assert len(parts)==33 and all(pool.map(lambda k:digest(part/k)==parts[k],parts))
    meta=dict(version='2.11',parent=PARENT,reference=parent['reference'],scope=parent['scope'],
        adoption='C0',dependencies=deps,support=paired['statuses'],access='deep_pm.final_release_v211.open_master',
        code=digest(Path(__file__)),protocol=digest(Path('docs/protocol_v211.md')),
        change_counts=dict(identity=0,pm=0,adopted_coefficients=0,amendments=0))
    with attach(b,meta) as db:
        db.execute('SET threads=44')
        db.execute("SET memory_limit='219GB'")
        db.execute("SET temp_directory=?",[os.environ['TMPDIR']])
        db.execute('CREATE TEMP TABLE tested211 AS SELECT DISTINCT physical_id FROM tested_visits_211')
        test=db.sql("""SELECT count(*),count(*) FILTER(WHERE zone=3)
             FROM scan_geometry SEMI JOIN tested211 USING(physical_id)
             WHERE status='finite' AND sdss_runs>0 AND nsc_member""").fetchone()
        assert test[0]==paired['n']
        print('paired IDs',test,flush=True)
        tally=db.sql("""SELECT count(*),count(*) FILTER(WHERE status='finite'),
             count(*) FILTER(WHERE zone=3),count(*) FILTER(WHERE zone=3 AND status='finite' AND sdss_runs>0 AND nsc_member),
             count(*) FILTER(WHERE r>=23.5 OR zone NOT BETWEEN 0 AND 3 OR
                (status='finite' AND (se_e IS NULL OR se_n IS NULL OR NOT isfinite(se_e+se_n))))
             FROM scan_geometry""").fetchone()
        assert tally==(902921192,518647598,739718236,270734238,0)
        assert parent['readback']['unique']==tally[0]
        meta['verified_unchanged_owner_shards']=len(parts)
        meta['readback']=dict(zip(['rows','finite','inside','joint','violations'],tally),
           unique_by_unchanged_hash=parent['readback']['unique'],tested=test[0],tested_inside=test[1])
        sample=db.sql("""SELECT count(*),count(*) FILTER(WHERE pmra IS DISTINCT FROM pm_e OR pmdec IS DISTINCT FROM pm_n
            OR (r IS NOT NULL AND r>=23.5) OR adopted_position_model<>'C0' OR scan_zone IS NULL
            OR extra_dcr_applied OR catalogue_version<>'2.11')
            FROM master WHERE key_id BETWEEN -12 AND -1""").fetchone()
        print('readback',tally,sample,flush=True)
        assert sample==(12,0)
        meta['readback']['amended_probe']=sample
    save_json(w/'release.json',meta)

if __name__=='__main__':
    assert os.environ['SLURM_JOB_ID']
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
