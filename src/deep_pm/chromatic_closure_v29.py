"""Insert only certified faster motions; preserve every previously adopted identity."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import os
import duckdb
import numpy as np
import pandas as pd
from .alias_closure_v25 import literal
from .chromatic_motion_v29 import stage,INCLUSION,extra_mask,PARTS
from .io import read_summary,save_json,digest
from .motion_adoption_v28 import control_gate,install_roles
from .native_motion_closure_v28 import native_keys,measurement_check
from .native_motion_parts_v28 import extract

def certified_trials(path,count):
    files=[]
    for i in range(count):
        stem='%04d-of-%04d'% (i,count)
        rec=read_summary(path/(stem+'.json'))
        ev=path/(stem+'.evidence.parquet')
        if digest(ev)!=rec['evidence'] or digest(path/(stem+'.parquet'))!=rec['output']:
            raise ValueError('Trial bytes changed')
        files.append(str(ev))
    return files

def run(b):
    work=b/'v2.9'
    w=b/'v2.8'
    old=w/'adoption'
    top=stage(b,'adopted')
    out=top/'v2.8/adoption'
    out.mkdir(exist_ok=True)
    target=out/'amendments.duckdb'
    if target.exists():
        raise ValueError('Already staged')
    src=w/'motion-evidence'
    facade=top/'v2.8/motion-evidence'
    if not facade.exists():
        facade.symlink_to(src,target_is_directory=True)
    assert facade.resolve()==src.resolve()
    assert read_summary(work/'decision.json')['adopted']=='C0'
    assert digest(old/'amendments.duckdb')==read_summary(old/'release.json')['amendment_database']
    new=work/'controls/v2.8/motion-evidence'
    original=certified_trials(src/'refits',512)
    additional=certified_trials(new/'refits',PARTS)
    db=duckdb.connect()
    db.execute("SET threads=26")
    db.execute("SET memory_limit='110GB'")
    db.execute("SET temp_directory=?",[os.environ['TMPDIR']])
    for cat,path in [('prior',old/'amendments.duckdb'),('e',src/'evidence.duckdb')]:
        db.execute(f'ATTACH {literal(path)} AS {cat} (READ_ONLY)')
    db.read_parquet(original,union_by_name=True).create_view('trials')
    db.read_parquet(additional,union_by_name=True).create_view('extra')
    db.read_parquet([x.replace('.evidence.parquet','.parquet') for x in original]).create_view('offers')
    projection='seed,route,trial,physical_id,speed,outcome'
    trial=db.sql('SELECT '+projection+' FROM trials').fetchdf()
    extra=db.sql('SELECT '+projection+' FROM extra').fetchdf()
    if extra.trial.eq('actual').any() or not extra_mask(extra.seed,extra.route).all():
        raise ValueError('Unexpected expanded controls')
    outcomes=pd.concat([trial,extra],ignore_index=True)
    if outcomes.duplicated(['seed','trial']).any():
        raise ValueError('Trials counted twice')
    db.execute("""CREATE TEMP TABLE members AS SELECT physical_id,unnest(any_value(ids)) AS id
        FROM offers GROUP BY 1""")
    db.execute("""CREATE TEMP TABLE overlap AS SELECT DISTINCT physical_id FROM members SEMI JOIN
       (SELECT id FROM members GROUP BY 1 HAVING count(*)>1) m USING(id)""")
    eligible=db.sql("""SELECT t.* FROM trials t ANTI JOIN overlap USING(physical_id)
                      WHERE outcome='eligible_for_global_competition'""").fetchdf()
    existing=db.sql('SELECT physical_id FROM prior.rows').fetchdf()
    assert len(existing)==254942
    fast=eligible.loc[eligible.speed.ge(300)&eligible.speed.lt(1000)]
    audit,passing=control_gate(outcomes,fast,INCLUSION)
    print('Nominal gate',audit,flush=True)
    db.register('fast',fast[['physical_id']].drop_duplicates())
    db.execute("""CREATE TEMP TABLE fresh AS SELECT * FROM offers SEMI JOIN fast USING(physical_id)
          QUALIFY row_number() OVER(PARTITION BY physical_id ORDER BY origin,source_checkpoint_sha)=1""")
    db.execute("""CREATE TEMP TABLE requested AS SELECT DISTINCT m.id,e.origin
        FROM members m SEMI JOIN fresh USING(physical_id) JOIN e.edges e ON e.detection_id=m.id
        WHERE e.trial='actual'""")
    origin=db.sql('SELECT * FROM requested').fetchdf()
    (out/'native').mkdir(exist_ok=True)
    binding=[digest(old/'release.json'),digest(work/'power.json'),digest(src/'evidence_summary.json'),
             digest(Path(__file__).with_name('native_motion_parts_v28.py'))]
    tasks=[(top,k,v.id.tolist(),binding) for k,v in origin.groupby('origin')]
    with ProcessPoolExecutor(max_workers=44) as pool:
        for i,_ in enumerate(pool.map(extract,tasks)):
            if i%500==0: print('Native checks',i,len(tasks),flush=True)
    paths=[str(out/'native'/(r[1]+'.parquet')) for r in tasks]
    db.read_parquet(paths).create_view('observations')
    assert db.sql('SELECT count(*) FROM observations').fetchone()[0]==len(origin)
    changes=measurement_check(db)
    db.execute("""CREATE TEMP TABLE nk AS SELECT DISTINCT native_label,detection_id FROM observations""")
    # A newly accepted trajectory must also be disjoint from old amendments
    # whose physical observation is archived with a different detection ID.
    db.read_parquet(str(old/'native/*.parquet')).create_view('old_visits')
    db.execute('''CREATE TEMP TABLE used_native AS SELECT DISTINCT o.native_label,o.detection_id FROM old_visits o
                  SEMI JOIN prior.adopted_members m ON o.detection_id=m.id''')
    assert not db.sql('SELECT count(*) FROM prior.adopted_members m ANTI JOIN used_native u ON m.id=u.detection_id').fetchone()[0]
    num,k=native_keys()
    db.execute(f"""CREATE TEMP TABLE competing AS WITH ids AS (
       SELECT DISTINCT t.detection_id,t.exposure_id,t.detector_id,t.survey,{num} AS k FROM e.edges t
       SEMI JOIN e.owners o ON o.id=t.detection_id), old AS (SELECT detection_id,{k} AS native_label FROM ids)
       SELECT DISTINCT n.detection_id FROM nk n JOIN old USING(native_label) WHERE old.detection_id<>n.detection_id
       UNION SELECT n.detection_id FROM nk n SEMI JOIN
         (SELECT native_label FROM nk GROUP BY 1 HAVING count(*)>1) q USING(native_label)
       UNION SELECT n.detection_id FROM nk n JOIN used_native u USING(native_label)
       UNION SELECT detection_id FROM inconsistent_native""")
    db.execute("""CREATE TEMP TABLE rejected AS SELECT DISTINCT physical_id FROM members SEMI JOIN fast USING(physical_id)
        SEMI JOIN competing ON id=detection_id""")
    bad=set(db.sql('SELECT * FROM rejected').fetchdf().physical_id)
    audit,keep=control_gate(outcomes,fast.loc[~fast.physical_id.isin(bad)],INCLUSION)
    if not keep<=passing-bad or set(existing.physical_id)&keep:
        raise ValueError('Unexpected promotion or previous amendment')
    db.register('keep',pd.DataFrame({'physical_id':pd.Series(sorted(keep),dtype='string')}))
    db.execute("""CREATE TEMP TABLE additions_only AS WITH per_visit AS (
          SELECT o.detection_id,any_value(o.survey) AS survey,
          CASE WHEN bool_or(coalesce(d.different_morphology,false)) THEN NULL ELSE any_value(o.morphology) END AS shape,
          bool_or(coalesce(d.different_morphology,false)) AS uncertain FROM observations o
          LEFT JOIN native_differences d USING(detection_id) GROUP BY o.detection_id), shapes AS (
          SELECT m.physical_id,median(shape) FILTER(WHERE v.survey='NSC' AND shape BETWEEN 0 AND 1) AS nsc_shape,
          list(DISTINCT CAST(shape AS INT) ORDER BY CAST(shape AS INT)) FILTER(WHERE v.survey='SDSS' AND shape IS NOT NULL) AS sdss_types,
          bool_or(uncertain) AS disputed FROM members m JOIN per_visit v ON m.id=v.detection_id GROUP BY m.physical_id),
          tags AS (SELECT physical_id,list_sort(list_distinct(flatten(list(lineage)))) AS alltags FROM offers
          SEMI JOIN keep USING(physical_id) GROUP BY physical_id)
          SELECT p.* REPLACE (s.nsc_shape AS median_nsc_class_star,coalesce(s.sdss_types,[]::INTEGER[]) AS sdss_native_types,
          t.alltags AS lineage,CASE WHEN s.disputed THEN list_append(p.source_flags,'morphology_archive_disagreement')
          ELSE p.source_flags END AS source_flags)
          FROM fresh p JOIN shapes s USING(physical_id) JOIN tags t USING(physical_id)""")
    db.execute('CREATE TEMP TABLE cleanrows AS SELECT * FROM prior.rows UNION ALL BY NAME SELECT * FROM additions_only')
    fresh=out/'staging'
    fresh.mkdir(exist_ok=True)
    import tempfile
    tmp=Path(tempfile.mkdtemp(dir=fresh))/'amendments.duckdb'
    db.execute(f'ATTACH {literal(tmp)} AS nextdb')
    db.execute('USE nextdb')
    db.execute('CREATE TABLE rows AS SELECT * FROM cleanrows')
    db.execute('CREATE TABLE adopted_members AS SELECT physical_id,unnest(ids) AS id FROM rows')
    n,unique=db.sql('SELECT count(*),count(DISTINCT id) FROM adopted_members').fetchone()
    if n!=unique:
        raise ValueError('Duplicate measurement')
    db.execute("""CREATE TABLE aliases AS SELECT DISTINCT o.physical_id AS previous_id,m.physical_id AS adopted_id
              FROM adopted_members m JOIN e.owners o USING(id)""")
    db.execute("""CREATE TABLE member_origins AS SELECT * FROM prior.member_origins UNION ALL BY NAME
          SELECT m.physical_id,r.id,r.origin FROM requested r JOIN adopted_members m USING(id)
          SEMI JOIN keep USING(physical_id)""")
    if db.sql("""SELECT count(*) FROM (SELECT o.physical_id FROM adopted_members m JOIN e.owners o USING(id)
          GROUP BY o.physical_id HAVING count(*)<>max(o.size) OR count(DISTINCT m.physical_id)>1)""").fetchone()[0]:
        raise ValueError('Incomplete physical identity')
    assert not db.sql('SELECT count(*) FROM (SELECT * FROM prior.aliases EXCEPT SELECT * FROM aliases)').fetchone()[0]
    assert not db.sql('SELECT count(*) FROM adopted_members ANTI JOIN member_origins USING(id,physical_id)').fetchone()[0]
    install_roles(db,top,True)
    adopted,unknown=db.sql('SELECT count(*),count(*) FILTER(WHERE r IS NULL) FROM rows').fetchone()
    replaced=db.sql('SELECT count(*) FROM aliases').fetchone()[0]
    assert adopted==len(keep)+254942
    db.close()
    tmp.replace(target)
    rec=out/'private_inputs.json'
    save_json(rec,dict(binding=binding,new=digest(new/'evidence_summary.json'),code=digest(Path(__file__)),
                     control=digest(work/'power.json'),trial_shas=[digest(Path(p)) for p in additional]))
    save_json(out/'assessment.json',dict(inputs=digest(rec),adopted=adopted,replaced=replaced,new=len(keep),
             unknown_r=unknown,field_disagreement=changes,withdrawn_due_to_native=len(bad),
             routes=[row for row in audit if row['speed_min']==300],original=digest(old/'assessment.json')))
    save_json(out/'staged.json',dict(parent_manifest=digest(b/'v2.7/main-production/master_catalogue.json'),
             amendment_database=digest(target),input_sha=digest(rec),assessment=digest(out/'assessment.json'),pilot=False))
    print('New',len(keep),'total',adopted,'aliases',replaced)

if __name__=='__main__':
    assert os.environ.get('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
