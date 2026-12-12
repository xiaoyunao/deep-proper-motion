"""Checkpoint-aware final readout after a signed training decision."""
import os,sys
from pathlib import Path
from .io import read_summary,digest,save_json

def finalize(b):
    from . import chromatic_endpoints_v29,chromatic_decision_v29,chromatic_pilot_v29,chromatic_motion_v29
    root=b/'v2.9'
    if not (root/'paired.json').exists():
        chromatic_pilot_v29.run(b,42,'final')
    if not (root/'pm_endpoint.json').exists():
        chromatic_endpoints_v29.run(b)
    if not (root/'decision.json').exists():
        chromatic_decision_v29.run(b)
    if read_summary(root/'decision.json')['adopted']=='C0':
        chromatic_motion_v29.price(b)

def readback(b):
    from . import motion_science_v28
    top=b/'v2.9/adopted'
    motion_science_v28.run(top,24)

def recovery(b):
    from . import motion_examples_v28,motion_truth_v28
    top=b/'v2.9/adopted'
    motion_truth_v28.run(top)
    motion_examples_v28.run(top)

def deliver(b):
    from . import chromatic_verify_v29,motion_delivery_v28
    root=b/'v2.9'
    top=root/'adopted'
    out=top/'v2.8/adoption'
    science=out/'science'
    if not (science/'external.json').exists():
        chromatic_verify_v29.external(b,out)
    chromatic_verify_v29.motion(b,out)
    motion_delivery_v28.run(top)
    doc=read_summary(out/'release.json')
    doc.update(version='v2.9',query='deep_pm.chromatic_stage_v29.open_master',
           decision=digest(root/'decision.json'),predecessor=digest(b/'v2.8/adoption/release.json'),
           native_opportunities=digest(science/'native.json'),external_errors=digest(science/'external.json'))
    # Keep pilot applicability distinct from adopted C0. Changing membership
    # invalidates the old pilot tag, even if the amended identity was a proposal.
    import duckdb
    from .alias_closure_v25 import literal
    pilot=root/'private_pilot.parquet'
    assert digest(pilot)==read_summary(root/'pilot.json')['sha']
    assert read_summary(root/'decision.json')['adopted']=='C0'
    side=root/'private_trial_support.parquet'
    with duckdb.connect() as db:
        db.execute("SET threads=16")
        db.execute(f"ATTACH {literal(out/'amendments.duckdb')} AS changed (READ_ONLY)")
        db.read_parquet(str(pilot)).create_view('pilot')
        db.execute("""CREATE TEMP TABLE eligibility AS SELECT physical_id,
           bool_and(obs_ri IS NOT NULL AND obs_gi IS NOT NULL) AS observed_colours,
           count(*) AS tested_visits,sum(supported::INTEGER)::BIGINT AS model_visits
           FROM pilot GROUP BY 1""")
        assert db.sql("FROM eligibility SELECT count(*)").fetchone()[0]==sum(read_summary(root/'pilot.json')['roles'].values())
        db.execute(f"""COPY (SELECT e.* FROM eligibility e ANTI JOIN changed.aliases a
          ON e.physical_id=a.previous_id ANTI JOIN changed.additions n USING(physical_id))
          TO {literal(side.with_suffix('.part'))} (FORMAT PARQUET, COMPRESSION ZSTD)""")
        side.with_suffix('.part').replace(side)
    doc.update(trial_support=digest(side),trial_input=digest(pilot),decision_record=digest(root/'pm_endpoint.json'),
               storage=digest(root/'storage.json'),controls=digest(science/'control_rates.json'))
    with checked_master(root,doc) as db:
        db.execute("SET threads=24")
        db.execute("SET memory_limit='85GB'")
        db.execute("SET temp_directory=?",[os.environ['TMPDIR']])
        verified=db.sql("""SELECT count(*),count(*) FILTER(WHERE pmra<>pm_e OR pmdec<>pm_n
            OR (r IS NOT NULL AND r>=23.5) OR trial_colour_support<>'not_tested') FROM master
            WHERE key_id BETWEEN -12 AND -1""").fetchone()
        if verified!=(12,0):
            raise ValueError('Release metadata inconsistent')
    save_json(root/'release.json',doc)

def checked_master(root,note):
    from .motion_master_v28 import open_master as query
    side=root/'private_trial_support.parquet'
    if digest(side)!=note['trial_support']:
        raise ValueError('Trial support changed')
    db=query(root/'adopted')
    db.read_parquet(str(side)).create_view('chromatic_support')
    db.execute('ALTER VIEW master RENAME TO signed_ground')
    db.execute("""CREATE TEMP VIEW master AS SELECT m.*, 'C0' AS adopted_position_model,
        CASE WHEN s.physical_id IS NULL THEN 'not_tested'
             WHEN NOT s.observed_colours THEN 'missing_colour'
             WHEN s.model_visits=0 THEN 'outside_domain'
             WHEN s.model_visits<s.tested_visits THEN 'partial'
             ELSE 'supported' END AS trial_colour_support,
        s.model_visits AS trial_supported_visits,s.tested_visits AS trial_total_visits
        FROM signed_ground m LEFT JOIN chromatic_support s USING(physical_id)""")
    return db

def open_master(base):
    root=Path(base)/'v2.9'
    note=read_summary(root/'release.json')
    if note['decision']!=digest(root/'decision.json') or note['amendment_database']!=read_summary(
          root/'adopted/v2.8/adoption/release.json')['amendment_database']:
        raise ValueError('Different adopted release')
    return checked_master(root,note)

if __name__=='__main__':
    assert os.environ.get('SLURM_JOB_ID')
    root=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    {'final':finalize,'readback':readback,'recovery':recovery,'deliver':deliver}[sys.argv[1]](root)
