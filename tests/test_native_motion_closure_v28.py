"""Exercise full native-conflict closure on a synthetic stratum above the fixed gate."""
from pathlib import Path
import duckdb
import numpy as np
import pandas as pd

from deep_pm.io import digest,read_summary,save_json
from deep_pm.native_motion_closure_v28 import run


def test_native_conflicts_revert_affected_rows(tmp_path,monkeypatch):
    monkeypatch.setenv("TMPDIR",str(tmp_path))
    b=tmp_path
    w=b/"v2.8"
    out=w/"adoption"
    native=out/"native"
    fits=w/"motion-evidence/refits"
    native.mkdir(parents=True)
    fits.mkdir(parents=True)
    n=6000
    ids=[f"d{i}" for i in range(n)]
    names=[f"s{i}" for i in range(n)]
    members=pd.DataFrame(dict(physical_id=names,id=ids))
    pairs=pd.concat([members.assign(origin="one"),members.iloc[:2].assign(origin="two")],ignore_index=True)
    seeds=pd.DataFrame(dict(physical_id=names,ids=[[v] for v in ids]))
    stem="0000-of-0001"
    seeds.to_parquet(fits/(stem+".parquet"),index=False)
    truths=pd.DataFrame(dict(seed=names,physical_id=names,trial="actual",route="nsc_only",
                             outcome="eligible_for_global_competition",speed=75.))
    truths.to_parquet(fits/(stem+".evidence.parquet"),index=False)
    signed=dict(output=digest(fits/(stem+".parquet")),evidence=digest(fits/(stem+".evidence.parquet")))
    save_json(fits/(stem+".json"),signed)
    p=out/"private_inputs.json"
    save_json(p,dict(implementation="c64ac702fdc2d818660d1161e9581f53f8de57382dff221b912271634de590aa",
                     shards={stem:signed},master="fixture"))
    dbpath=out/"amendments.duckdb"
    with duckdb.connect(str(dbpath)) as db:
        for name,tab in [("membership",members),("observed",pairs),("seed_table",seeds)]:db.register(name,tab)
        db.sql("create table rows as select *,ids as fit_ids,'one' as origin,'one' as owner, 75. as pm_e, 0. as pm_n,NULL::DOUBLE as median_nsc_class_star,[]::int[] as sdss_native_types, []::varchar[] as source_flags from seed_table")
        db.sql("create table adopted_members as from membership")
        db.sql("create table member_origins as from observed")
        db.sql("create table aliases as select concat('old-',physical_id) as previous_id,physical_id as adopted_id from membership")
    binding=[digest(dbpath),digest(p),"fixture"]
    for k,g in pairs.groupby("origin"):
        rows=pd.DataFrame(dict(detection_id=g.id,survey="NSC",exposure_id="42",detector_id="3",
                            native_label="NSC|42|3|"+g.id,ra_deg=1.,dec_deg=0.,observation_time=57000.,
                            band="r",instrument="DECam",time_scale="TT",morphology=.5,quality_flags="0",
                            sigma_east_mas=30.,sigma_north_mas=30.,magnitude=21.,magnitude_error=.1))
        if k=="two":
            rows.loc[rows.detection_id=="d0","observation_time"]+=.01
            rows.loc[rows.detection_id=="d1","morphology"]=.4
        fp=native/(k+".parquet");rows.to_parquet(fp,index=False)
        save_json(fp.with_suffix(".json"),dict(inputs=[binding,"acquisition"],sha=digest(fp)))
    save_json(out/"native_part_0_1.json",dict(binding=binding,origins=2,rows=len(pairs)))
    with duckdb.connect(str(w/"motion-evidence/evidence.duckdb")) as db:
        db.sql("create table edges(detection_id varchar,exposure_id varchar,detector_id varchar,survey varchar)")
        db.sql("insert into edges values ('d2@alternate','42','3','NSC')")
        db.sql("create table owners as select detection_id as id from edges")
    for i,path in enumerate(("v2.7/main-production/graph","v2.7/reference-cost/graph","v2.4/joint/graph")):
        folder=b/path;folder.mkdir(parents=True)
        with duckdb.connect(str(folder/"reference.duckdb")) as db:
            if i==2:db.sql("create table clean(detection_id varchar,reference varchar,is_holdout boolean)")
            else:db.sql("create table active(detection_id varchar,reference varchar)")
    flags=b/"v2.7/reference-flags";flags.mkdir()
    pd.DataFrame({"detection_id":["unused"]}).to_parquet(flags/"group.parquet")
    run(b,parts=1)
    stats=read_summary(out/"assessment.json")
    assert stats["adopted"]==stats["replaced"]==n-2
    assert stats["field_disagreement"]["epoch"]==1
    assert stats["accepted_with_morphology_disagreement"]==1
    with duckdb.connect(str(dbpath),read_only=True) as db:
        assert db.sql("select physical_id from rows where physical_id in ('s0','s2')").fetchall()==[]
        assert db.sql("select median_nsc_class_star,source_flags from additions where physical_id='s1'").fetchone()==(None,["morphology_archive_disagreement"])

def test_one_master_resolves_nested_read_only_parent(tmp_path):
    from deep_pm.motion_master_v28 import open_master

    production = tmp_path / 'v2.7/main-production'
    parent = production / 'closure'
    parent.mkdir(parents=True)
    adopted = tmp_path / 'v2.8/adoption'
    adopted.mkdir(parents=True)
    save_json(production / 'master_catalogue.json', {})
    with duckdb.connect(str(parent / 'master.duckdb')) as db:
        db.sql("create table candidates as select unnest(['kept','replaced']) physical_id,unnest([1,2]) as key_id")
        db.sql('create view accepted_unlabelled as from candidates')
        db.sql('create view master as from accepted_unlabelled')
    with duckdb.connect(str(adopted / 'amendments.duckdb')) as db:
        db.sql("create table aliases as select 'replaced' previous_id")
        db.sql("create table additions as select 'adopted' physical_id,-1 AS key_id")
        db.sql('create table member_origins(id varchar)')
    save_json(adopted / 'release.json', dict(parent_manifest=digest(production / 'master_catalogue.json'),
        amendment_database=digest(adopted / 'amendments.duckdb')))
    with open_master(tmp_path) as db:
        db.values([1]).create_view('science_projection')
        assert db.sql('from science_projection').fetchall() == [(1,)]
        assert db.sql('select physical_id from master order by physical_id').fetchall() == [('adopted',), ('kept',)]
        assert db.sql('select physical_id from master where key_id between -16 and -1').fetchall() == [('adopted',)]
