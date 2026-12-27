"""No service calls or catalogue access; all fixtures are private and synthetic."""
from pathlib import Path
import duckdb
import pytest
from deep_pm import auxsafe_v223 as s


def test_exact_members_and_scope(tmp_path):
    b=tmp_path.resolve()
    d=b/s.DIR
    d.mkdir(mode=0o700,parents=True)
    for n in [*s.NAMES,s.LABEL]:
        p=b/n
        p.write_bytes(b'test')
        p.with_suffix('.json').write_text('{}')
    s.exact(b,s.NAMES)
    s.clear_alias(b,b/s.LABEL)
    for x in (d,d.parent,b,b/s.NAMES[0]):
        with pytest.raises(s.guard.Refused):
            s.clear_alias(b,x)
    for names in [s.NAMES[:-1],[s.LABEL],s.NAMES+s.NAMES]:
        with pytest.raises(s.guard.Refused):
            s.exact(b,names)
    (d/'x').symlink_to(b/s.NAMES[0])
    with pytest.raises(s.guard.Refused):
        s.exact(b,s.NAMES)


def test_equal_by_identity_and_field():
    with duckdb.connect() as db:
        db.execute("create table stage as select * from (values ('s',NULL,4.), ('t',true,6.)) a(physical_id,a,b)")
        db.execute("create table merged as select * from stage order by physical_id desc")
        assert s.same(db,'stage','merged')['n']==2
        for change in ["update merged set a=true","update merged set b=b+1",
                       "update merged set physical_id='s'","update merged set physical_id='u' where physical_id='s'",
                       "update merged set physical_id=NULL where physical_id='t'",
                       'alter table merged add column q integer']:
            db.execute('begin')
            db.execute(change)
            with pytest.raises(s.guard.Refused):
                s.same(db,'stage','merged')
            db.execute('rollback')
        x=s.Recreate(db)
        x.execute("copy (select * from stage) to 'regenerated' (format parquet,compression zstd)")
        assert s.same(db,'regenerated','merged')['differences']==0
        with pytest.raises(s.guard.Refused):
            x.execute("copy (select * from stage) to 'unregistered' (format parquet,compression zstd)")


def test_replay_production_projection(tmp_path,monkeypatch):
    from deep_pm import accept_qsafe_v223 as actual
    b=tmp_path.resolve()
    (b/s.DIR).mkdir(parents=True)
    (b/'v2.23/index').mkdir()
    monkeypatch.setenv('TMPDIR',str(b))
    with duckdb.connect() as db:
        db.execute("""create table label as select '0' physical_id, 2 main_cam, true confirmed""")
        db.sql('select * from label').write_parquet(str(b/s.LABEL))
        db.execute("""create table fake as select 0::varchar physical_id,'finite' status,'joint_multi_epoch' as mode,
              3 scan_zone,18 r,2. ra_deg,4. dec_deg,6. pm_e,7. pm_n,9 ve,0 cen,5 vn,4 ind_e,9 ind_n,
              2 sdss_runs,11 nsc_nights,16 span_years,123 run,5 night,6 dominant_group,
              true pointlike,false high_quality,false loose,false competition,5 k,true held,
              4 obs_gi,0 component,true edge,0.8 maximum_group_leverage,10 nfit,20 passes,
              false holdout_reference,false reference_used,0 reference_count,2 cam""")
        for i,n in enumerate(s.NAMES):
            src=b/'v2.23/index'/Path(n).name
            db.sql(f'select * replace ({i}::varchar as physical_id) from fake').write_parquet(str(src))
            with duckdb.connect() as trial:
                actual.project_part(trial,src,b/s.LABEL,b/n)
        db.read_parquet([str(b/n) for n in s.NAMES]).write_parquet(str(b/s.MERGED))
    ok=s.equivalent(b,s.NAMES[0],33)
    assert ok['merged']['n']==33 and ok['repeated']['n']==1


def test_producer_must_have_final_job(tmp_path):
    b=tmp_path.resolve()
    (b/'private_jobs.txt').write_text('11 user index\n12 user qsafe\n14 user storage aux\n')
    p=b/'14.acct'
    for state in ['RUNNING','FAILED','COMPLETED']:
        p.write_text('11|dpm223-index|COMPLETED|0\n12|dpm223-qsafe|'+state+'|0\n')
        if state=='COMPLETED':
            assert s.terminal(b,'14')['12'][1]==state
        else:
            with pytest.raises(s.guard.Refused):
                s.terminal(b,'14')
