"""A candidate is usable only after both original members and sky neighbours close."""
import pytest

duckdb = pytest.importorskip("duckdb")
import healpy as hp
import pandas as pd

from deep_pm import increment_closure_v26 as closure
from deep_pm.io import digest, save_json
from deep_pm import mother_catalogue_v26 as mother


def test_signed_inputs_and_persistent_unique_view(tmp_path, monkeypatch):
    frozen = tmp_path / "v2.4/joint"
    catalogue = frozen / "catalogue"
    catalogue.mkdir(parents=True)
    registry = frozen / "registration"
    registry.mkdir()
    part = tmp_path / "v2.6/incremental/core.parquet"
    part.parent.mkdir(parents=True)
    (part.parent.parent / "public").mkdir()
    marker = catalogue / "v22_catalogue_ownership_summary.json"
    save_json(marker, {"frozen": True})
    monkeypatch.setattr(closure, "CLOSURE", digest(marker))
    monkeypatch.setattr(mother, "CLOSURE", digest(marker))
    save_json(registry / "private_full_coordinate_plan.json",
              {"cores": [{"core": "core", "source_receipt_sha256": "original"}]})
    with duckdb.connect(str(catalogue / "catalogue.duckdb")) as db:
        covcols=",".join(f"{int(i==j)}.0 as cov_{i}{j}" for i in range(4) for j in range(i,4))
        db.execute("create table accepted as select 8. as ra_deg,0. as dec_deg,? as pixel128,"
                   "'old' as member_sha256,1 as src,'core' as owner,'core' as core,2015.5 as reference_epoch,"
                   "1. as pm_e,1. as pm_n,3. as se_e,3. as se_n,'graph' as reference_model_sha256,"
                   "3 as n_members,'r_existing' as kind,10. as joint_span,"+covcols,
                   [int(hp.ang2pix(128, 8., 0., lonlat=True))])
    states = [
        dict(member_key=str(i), ra=float(5+i), dec=0., mode="joint_multi_epoch", epoch=2015.5,
             pm_e=1., pm_n=2., se_e=3., se_n=2., span=10., flags=["test"], graph="graph",
             nsc_shape="point", ids=ids, covariance=[1.]*16, solution_provenance="ground_M0", status="finite_candidate")
        for i, ids in enumerate([["unique"], ["shared", "a"], ["shared", "b"], ["near-old"]])
    ]
    pd.DataFrame(states).to_parquet(part)
    save_json(part.with_suffix(".json"), {"ticket": {"input": "original"}, "sha256": digest(part)})
    for key, value in {"SLURM_JOB_ID": "test", "SLURM_CPUS_PER_TASK": "2", "TMPDIR": str(tmp_path)}.items():
        monkeypatch.setenv(key, value)
    closure.run(tmp_path, "all")
    with duckdb.connect(str(tmp_path / "v2.6/closure/all/physical.duckdb"), read_only=True) as db:
        assert db.sql("select member_key from incremental_solutions").fetchall() == [("0",)]
        assert db.sql("select count(*) from new_states where competing_member").fetchone() == (2,)
        assert db.sql("select count(*) from new_states where old_near").fetchone() == (1,)
    with mother.open_mother(tmp_path, "all") as db:
        assert db.sql("select physical_id from ground order by physical_id").fetchall() == [("0",),("old",)]
        assert db.sql("select count(*) from ground where recommended_long_joint").fetchone() == (2,)
        assert db.sql("select len(covariance) from ground").fetchall() == [(16,), (16,)]


def test_resolved_boundary_row_keeps_its_original_reason():
    with duckdb.connect() as db:
        db.execute("""create table inputs as select 'initial' as member_key,'/input/a.parquet' as filename,
                   ['d'] as ids,'cross_owner_deferred' as status,'joint_multi_epoch' as mode,[]::varchar[] as flags,
                   'sha' as graph,7. as ra,0. as dec,NULL::varchar as initial_member_key,NULL::varchar as owner""")
        db.execute("""insert into inputs select 'final','/boundary/a.parquet',ids,'finite_candidate',mode,
                   flags,graph,ra,dec,'initial','b' from inputs""")
        db.execute("create table new_states as select 'final' as member_key,true as unique_identity")
        mother.attach_candidate_ledger(db,True)
        assert db.sql("select status,final_disposition,final_ground_key from candidate_ledger").fetchall() == [
            ("cross_owner_deferred","unique_ground","final")]


def test_stripe_index_preserves_competitors_across_ra_zero():
    from deep_pm.stripe_increment_v26 import index_stripe, stripe_candidates

    states = pd.DataFrame({
        "member_key": ["west", "east", "wrong_dec", "far", "border", "other"],
        "ra": [359.999, .001, 0., 180., 1.001, 358.9],
        "dec": [0., 0., 1., 0., 0., 0.],
        "unique_identity": [False, True, True, True, False, True],
        "long_joint": False, "mode": "nsc_only", "pm_e": 1., "pm_n": 2.,
    })
    stars = pd.DataFrame({"dec": [-.2, .2]})
    with duckdb.connect() as db:
        db.register("new_states", states)
        db.execute("ATTACH ':memory:' AS m0")
        db.execute("""CREATE TABLE m0.accepted AS SELECT 'original' AS member_sha256,
                      359.995 AS ra_deg, 0. AS dec_deg, 1. AS pm_e, 2. AS pm_n""")
        index_stripe(db, stars)
        for sector, expected in ((0, {"original","west","east","border"}),
                                 (359, {"original","west","east"}), (180, {"far"})):
            found = stripe_candidates(db, sector, stars)
            assert set(found.member_key) == expected
            if "west" in expected:
                assert not found.set_index("member_key").loc["west", "valid"]


def test_parallel_tracks_preserve_skips_order_and_values():
    from deep_pm.dense_increment_v26 import parallel_rows

    def evaluate(part):
        for index in part:
            if index % 7:
                yield (index, index*index)

    tracks = list(range(1500))
    assert list(parallel_rows(evaluate, tracks, 3)) == list(evaluate(tracks))


def test_fixed_star_transitions_separate_reassignment_and_new_recovery():
    from deep_pm.mode_validation_v26 import hlc_transitions

    stars = pd.DataFrame({
        "mag_bin": ["22.5-23"]*5, "mode": ["frozen_m0","joint_multi_epoch","joint_multi_epoch","nsc_only",None],
        "long_joint": [False,True,True,False,False], "ours_e": [1.,1.,None,1.,None],
        "ours_n": [2.,2.,None,2.,None], "inc_e": 1., "inc_n": 2., "pm_e": 0., "pm_n": 0.,
    })
    row, = hlc_transitions(stars)
    assert row["before"] == row["expanded"] == 3
    assert row["reassigned_to_added_long"] == row["previously_missing_added_long"] == 1
    assert row["lost_with_other_finite"] == row["lost_from_expanded"] == 1
    assert row["previously_missing_delta"]["n"] == 1
