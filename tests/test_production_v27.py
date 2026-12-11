import numpy as np
import pandas as pd
import pytest
from deep_pm.production_targets_v27 import fit_row
from deep_pm.unified_selection_v27 import photometric_visits, source_photometry, target_mask


def test_valid_r_survives_exclusion_from_astrometry():
    d=pd.DataFrame(dict(detection_id=["a","b"],survey=["NSC","NSC"],band=["g","r"],
                       ra_deg=[3.,3.],dec_deg=[1.,1.],observation_time=[55000.,56000.],
                       sigma_east_mas=[400.,np.nan],sigma_north_mas=[42.,10.],
                       magnitude=[20.,22.7],magnitude_error=[.1,.2],quality_flags=["0","0"]))
    assert target_mask(d,None).tolist()==[True,False]
    result=source_photometry(photometric_visits(d,None),np.arange(2),np.array([0]))
    assert result["select_mag"]==22.7 and result["phot_only_r_count"]==1


def test_adopted_native_variance_budget():
    visits=np.arange(4)
    group=np.array(["SDSS:1","NSC:1","NSC:2","NSC:3"])
    epoch=np.array([2001.,2014.,2015.,2019.])
    xy=(epoch-2015.5)[:,None]*np.array([3.,4.])[None,:]
    p=np.broadcast_to(np.eye(2)*2900,(4,2,2))
    raw=np.broadcast_to(np.eye(2)*400,(4,2,2))
    model=((10.,0.),group,np.zeros((4,2)),np.zeros((4,48,2)),np.zeros((4,2,2)),"abc")
    result=fit_row(visits,(np.array(["SDSS","NSC","NSC","NSC"]),np.zeros(4,int),visits,
                          xy,epoch,p,raw,epoch,group,group),[model])
    np.testing.assert_allclose([result["pm_e"],result["pm_n"]],[3,4],atol=1e-8)
    terms=np.sum([result[k] for k in ["sdss_var","nsc_var","floor_var","shared_reference_var"]],axis=0)
    np.testing.assert_allclose(terms,np.diag(np.reshape(result["cov4"],(4,4)))[[1,3]])


def test_direct_covariance_preserves_two_short_visits(monkeypatch):
    from deep_pm import production_targets_v27 as targets
    original=targets.icrs_motion
    def unfavorable_rounding(*args):
        out=original(*args)
        out["covariance"][0,0]*=1-1e-9
        return out
    monkeypatch.setattr(targets,"icrs_motion",unfavorable_rounding)
    rng=np.random.default_rng(5)
    time=np.array([2018.,2018.+5.623e-6])
    xy=rng.normal(size=(1,2))*1e6+rng.normal(size=(2,2))*12000
    a=rng.normal(size=(2,2,2))*300
    raw=a@a.transpose(0,2,1)
    cov=raw+np.eye(2)*2500
    group=np.array(["NSC:1","NSC:2"])
    models=[((10.,-22.),group,np.zeros((2,2)),rng.normal(size=(2,48,2))*20,np.zeros((2,2,2)),"ref")]
    row=fit_row(np.arange(2),(np.array(["NSC"]*2),np.zeros(2,int),np.arange(2),xy,time,
                             cov,raw,time,group,group),models)
    assert row["stabilized_covariance"] and row["status"]=="finite"
    c=np.array(row["cov4"]).reshape(4,4)
    scale=np.sqrt(np.diag(c))
    np.linalg.cholesky(c/scale[:,None]/scale)


@pytest.mark.parametrize("disk_index",[False,True])
def test_physical_ownership_quarantines_nonnested_competitors(tmp_path,disk_index):
    duckdb=pytest.importorskip("duckdb")
    pa=pytest.importorskip("pyarrow")
    from deep_pm.production_closure_v27 import create_index,partitions,conflicts,verify_unique_members
    ids=[["a","b"],["a","b"],["a","b","c"],["p","q"],["q","r"],["z"],["q0"]]
    data=pa.table(dict(physical_id=["A","A","B","C","D","E","F"],origin=["X","Y","X","X","X","X","X"],
        owner=["X"]*6+[None],status=["finite"]*7,reference_model_sha=["m"]*7,
        fit_member_sha=["A","A","B","C","D","E","F"],ra_deg=[1.]*7,dec_deg=[2.]*7,
        pm_e=[3.]*7,pm_n=[4.]*7,ids=ids))
    with duckdb.connect() as db:
        db.register("raw",data)
        create_index(db,tmp_path if disk_index else None)
        assert db.sql("SELECT key_id,physical_id FROM picked ORDER BY key_id").fetchall()==list(enumerate("ABCDEF",1))
        files=partitions(db,tmp_path)
        conflicts(db,files)
        assert db.sql("SELECT physical_id FROM accepted_unlabelled ORDER BY physical_id").fetchall()==[("B",),("E",),("F",)]
        verify_unique_members(db,files)
        db.execute("INSERT INTO accepted_ids SELECT key_id FROM picked WHERE physical_id='A'")
        with pytest.raises(ValueError,match="duplicated"):
            verify_unique_members(db,files)
        create_index(db,tmp_path if disk_index else None)
        conflicts(db,partitions(db,tmp_path))
        assert db.sql("SELECT physical_id FROM accepted_unlabelled ORDER BY physical_id").fetchall()==[("B",),("E",),("F",)]


def test_competition_audit_keeps_dense_and_within_claim_repeats(tmp_path):
    duckdb=pytest.importorskip("duckdb")
    from deep_pm.production_closure_v27 import conflicts,partitions,verify_unique_members
    with duckdb.connect() as db:
        db.execute("""CREATE TABLE chosen AS
                        SELECT 1::BIGINT key_id,['repeat','repeat'] ids
                        UNION ALL SELECT i,['dense'] FROM range(2,67) t(i)""")
        db.execute("""CREATE TABLE picked AS SELECT key_id,list_count(ids) AS size,
                        'model' AS reference_model_sha,'core' AS owner,false AS inconsistent,
                        15.0 ra_deg,0.0 dec_deg FROM chosen""")
        files=partitions(db,tmp_path)
        conflicts(db,files)
        assert db.sql("SELECT count(*) FROM accepted_ids").fetchone()==(1,)
        with pytest.raises(ValueError,match="duplicated"):
            verify_unique_members(db,files)
        db.execute("DELETE FROM accepted_ids WHERE key_id=1")
        verify_unique_members(db,files)
        db.execute("INSERT INTO accepted_ids VALUES (3)")
        with pytest.raises(ValueError,match="duplicated"):
            verify_unique_members(db,files)


def test_science_readout_projection_uses_adopted_physical_sources(tmp_path):
    duckdb=pytest.importorskip("duckdb")
    from deep_pm.production_science_v27 import scientific_readout,science_projection
    closure=tmp_path/"closure"
    origins=tmp_path/"origins"
    closure.mkdir(); origins.mkdir()
    (closure/"receipt.json").write_text("{}")
    with duckdb.connect(str(closure/"master.duckdb")) as db:
        db.execute("""CREATE TABLE picked AS SELECT i AS key_id, md5(i::VARCHAR) AS physical_id,
                      CASE WHEN i%2=0 THEN 'a' ELSE 'b' END AS origin,(i=4) AS inconsistent
                      FROM range(1,7) t(i)""")
        db.execute("CREATE TABLE unresolved AS SELECT 2::BIGINT AS key_id")
        db.execute("CREATE TABLE subset_alias AS SELECT 3::BIGINT AS key_id")
        db.execute("""CREATE TABLE calibration_roles AS SELECT 1::BIGINT AS key_id,true AS used_reference,
                            false AS held_reference,1 AS reference_count""")
        db.execute("""CREATE TABLE raw AS SELECT physical_id,origin,1.0 AS ra_deg,2.0 AS dec_deg,3.0 AS pm_e,
                      4.0 AS pm_n,20. AS r,'joint' AS mode,'finite' AS status,16.0 AS span_years,
                      'g' AS dominant_group,['bounded_motion_candidate'] AS source_flags,
                      repeat([1.0],16) AS cov4,[0.1,0.2] AS sdss_var,[0.2,0.3] AS nsc_var,
                      [0.3,0.2] AS floor_var,[0.4,0.3] AS shared_reference_var FROM picked""")
        db.execute("""CREATE VIEW master AS SELECT r.*,coalesce(used_reference,false) AS reference_used,
             coalesce(held_reference,false) AS holdout_reference,coalesce(reference_count,0) AS reference_count
             FROM raw r JOIN picked p USING(physical_id,origin) LEFT JOIN calibration_roles c USING(key_id)
             WHERE key_id IN (1,5,6)""")
        for origin in "ab":
            db.execute(f"COPY (SELECT * FROM raw WHERE origin='{origin}') TO '{origins/(origin+'.parquet')}'")
    with duckdb.connect(str(closure/"master.duckdb"),read_only=True) as db:
        expected=db.sql(f"{science_projection('master')} ORDER BY physical_id").fetchall()
        for _ in range(2):
            scientific_readout(db,[{"core":origin} for origin in "ab"],closure,{"summary":{"master":3}})
            assert db.sql("SELECT * FROM science_master ORDER BY physical_id").fetchall()==expected


def test_release_can_reuse_completed_readout_verification(tmp_path):
    from deep_pm.io import digest,save_json
    from deep_pm.production_model_v27 import release
    root=tmp_path/"v2.7/main-production"
    closure=root/"closure"
    public=tmp_path/"v2.7/public"
    (closure/"science-readback").mkdir(parents=True)
    public.mkdir()
    archive=closure/"master.duckdb"
    archive.write_bytes(b"signed catalogue")
    receipt=closure/"receipt.json"
    save_json(receipt,dict(binding=dict(scope="complete"),duckdb_sha=digest(archive),
                           summary=dict(measured_origins=18110,master=6,database_bytes=archive.stat().st_size)))
    sha=digest(receipt)
    save_json(closure/"science-readback/inputs.json",dict(closure=sha))
    for path in ("adopted_reference.json","dcr_decision.json"):
        save_json(root/path,{})
    save_json(public/"v27_production_closure_complete_summary.json",{})
    save_json(public/"v27_production_science_complete_summary.json",dict(closure=sha,origins=18110))
    save_json(public/"v27_production_area_complete_summary.json",
              dict(closure=sha,registered_origins=18110,source_closure_bound=True))
    release(tmp_path,reuse_readout_verification=True)
    target=root/"master_catalogue.json"
    assert target.is_file()
    release(tmp_path)
    archive.write_bytes(b"changed catalogue")
    with pytest.raises(ValueError,match="readout's master verification"):
        release(tmp_path,reuse_readout_verification=True)


def test_stellar_readout_stages_seam_and_rejected_motion(tmp_path):
    duckdb=pytest.importorskip("duckdb")
    from deep_pm.production_science_v27 import box_positions,stellar_positions
    frame=pd.DataFrame(dict(physical_id=["west","east","far"],ra_deg=[359.999,.001,100.],
                            dec_deg=[0.]*3,pm_e=[None,3.,4.],pm_n=[None,4.,5.],mode=["position_only"]*3,r=[22.]*3))
    with duckdb.connect(str(tmp_path/"master.duckdb")) as db:
        db.register("fixture",frame)
        db.execute("CREATE TABLE master AS SELECT * FROM fixture")
    with duckdb.connect(str(tmp_path/"master.duckdb"),read_only=True) as db:
        stellar_positions(db,frame.iloc[:0],[dict(spec=dict(ra=[359.99,360.01],dec=[-.01,.01]))])
        result=box_positions(db,(359.99,360.01),(-.01,.01),.018).set_index("physical_id")
        assert set(result.index)=={"west","east"}
        assert not result.loc["west","valid"]


def test_motion_membership_uses_physical_sdss_identity():
    from deep_pm.production_motion_v27 import visit_key
    numeric=(301<<48)|(314<<32)|(2<<29)|(41<<16)|302
    assert visit_key("SDSS","SDSS:"+str(numeric),"ignored",2)==visit_key("SDSS","SDSS:314:2:41:302","ignored",2)
    assert visit_key("NSC","NSC:c4d.10.3.42@exp","NSC:exp",3)==visit_key("NSC","NSC:c4d.10.3.42","NSC:exp",3)
    assert visit_key("NSC","NSC:c4d.10.3.42","NSC:other",3)!=visit_key("NSC","NSC:c4d.10.3.42","NSC:exp",3)


def test_indexed_epoch_owners_match_unindexed_half_open_boundaries():
    from deep_pm.production_targets_v27 import indexed_owner,owner_cells,sky_owner
    entries=[dict(core="west"),dict(core="east"),dict(core="north")]
    boxes=np.array([[359.7,360.2,-.15,.5],[.2,.7,-.15,.5],[21.8,23.,87.,89.]])
    buckets=owner_cells(entries,boxes)
    for ra in [359.6,359.7,0.,360.,.2,.7,21.8,22.,23.]:
        for dec in [-.15,-.149,.0,.499,.5,87.,88.,89.,90.]:
            assert indexed_owner(ra,dec,buckets)==sky_owner(ra,dec,entries,boxes)


def test_external_opportunity_keeps_disputed_matches_as_failures():
    from deep_pm.production_science_v27 import one_external_identity
    stars=pd.DataFrame(dict(identity=[1,1,2,3,4],ground_id=["a","b","c","c","d"],matched=[True]*5,
                            mode=["joint_multi_epoch"]*5,state=[5]*5,dm_e=[1.]*5,dm_n=[1.]*5,
                            adopted_e=[1.]*5,adopted_n=[1.]*5))
    resolved=one_external_identity(stars,"identity")
    assert resolved.identity.tolist()==[1,2,3,4]
    assert resolved.matched.tolist()==[False,False,False,True]
    assert resolved.dm_e.isna().sum()==3


def test_area_readout_streams_actual_joint_cells(tmp_path,monkeypatch):
    pytest.importorskip("duckdb")
    from deep_pm.production_area_v27 import integrate
    monkeypatch.setenv("TMPDIR",str(tmp_path))
    tile=90*360
    n=20
    early,late=(tmp_path/(s+".parquet") for s in ("early","late"))
    pd.DataFrame(dict(id=[tile*n**2],lo=[52000.],hi=[52000.],first_group=[1],last_group=[1])).to_parquet(early)
    pd.DataFrame(dict(id=[tile*n**2],lo=[57000.],hi=[57200.],first_group=[3],last_group=[5])).to_parquet(late)
    totals,cells=integrate(dict(early=[early],late=[late]),tmp_path,[dict(spec=dict(ra=[0.,1.],dec=[0.,1.]))],n)
    assert len(cells)==1
    assert totals[0]>0
    np.testing.assert_array_equal(totals>0,[True,True,False,True,True,True])


def test_production_origin_checkpoint_and_rank_status(monkeypatch,tmp_path):
    from deep_pm import production_targets_v27 as targets
    from deep_pm.io import digest,save_json
    from deep_pm.precision_v03 import calibration_groups
    source=tmp_path/"raw"
    source.mkdir()
    stages=tmp_path/"v2.7/main-production/origins"
    stages.mkdir(parents=True)
    path=source/"detections.csv"
    frame=pd.DataFrame(dict(detection_id=["sd","n1","n2","isolated"],survey=["SDSS","NSC","NSC","NSC"],
        band=["r","g","r","r"],exposure_id=["SDSS:17","NSC:e1","NSC:e2","NSC:e3"],detector_id=[1]*4,
        instrument=["SDSS","DECam","DECam","DECam"],time_scale=["TT"]*4,morphology=[6.,.5,.2,.6],
        ra_deg=[10.,10.00001,10.00002,10.1],dec_deg=[0.]*4,observation_time=[52000,57000,57500,57200],
        sigma_east_mas=[30.,35.,np.nan,100.],sigma_north_mas=[22.,23.,34.,100.],
        magnitude=[24.,21.,22.,21.],magnitude_error=[.1]*4,quality_flags=["0"]*4))
    frame.to_csv(path,index=False)
    manifest=source/"run_manifest.json"
    save_json(manifest,dict(stages={"normalize":[dict(state="completed",outputs={"detections.csv":digest(path)})]}))
    entry=dict(core="core",source=str(source),source_receipt_sha256=digest(manifest),spec={"ra":[9.,11.],"dec":[-1.,1.]})
    groups=calibration_groups(frame)
    model=((10.,0.),groups,np.zeros((4,2)),np.zeros((4,48,2)),np.zeros((4,2,2)),"abc")
    monkeypatch.setattr(targets,"registry",lambda root:([entry],np.array([[9.,11.,-1.,1.]])))
    monkeypatch.setattr(targets,"registry_digest",lambda root:"registry")
    monkeypatch.setattr(targets,"source_files",lambda base,core:[])
    monkeypatch.setattr(targets,"raw_errors",lambda *args:0)
    monkeypatch.setattr(targets,"context",lambda base,small:({g:(0,i) for i,g in enumerate(groups)},[model],"ref","model"))
    monkeypatch.setattr(targets,"sdss_rows",lambda ids,arc:pd.DataFrame(dict(flags=[0],flags2=[0],r=[24.],er=[.1]),index=["sd"]))
    monkeypatch.setattr(targets,"historical_members",lambda *a:iter([(np.arange(3),"member")]))
    result=targets.one((tmp_path,0,tmp_path))
    assert result["records"]==2 and result["counts"]["finite"]==1
    main=pd.read_parquet(stages/"core.parquet")
    valid=main.query("status=='finite'").iloc[0]
    assert valid.r==22.0 and valid.phot_only_r_count==1 and len(valid.cov4)==16
    assert pd.isna(main.query("status=='insufficient_time_rank'").iloc[0].pm_e)
    assert targets.one((tmp_path,0,tmp_path))["ticket"]==result["ticket"]
    (stages/"core.json").rename(stages/"first-receipt")
    parallel=targets.one((tmp_path,0,tmp_path,False,2))
    assert parallel["counts"]==result["counts"]
    assert parallel["core.parquet"]==result["core.parquet"]
    assert parallel["core.ledger.parquet"]==result["core.ledger.parquet"]
    path.write_text(path.read_text()+"\n")
    with pytest.raises(ValueError,match="Unverified input"):
        targets.one((tmp_path,0,tmp_path))
    frame.iloc[:0].to_csv(path,index=False)
    save_json(manifest,dict(stages={"normalize":[dict(state="completed",outputs={"detections.csv":digest(path)})]}))
    entry.update(core="empty",source_receipt_sha256=digest(manifest))
    monkeypatch.setattr(targets,"historical_members",lambda *a:iter(()))
    empty=targets.one((tmp_path,0,tmp_path))
    assert empty["records"]==empty["detections"]==0
    assert (stages/"empty.json").is_file()
