"""A candidate is usable only after both original members and sky neighbours close."""
import pytest

duckdb = pytest.importorskip("duckdb")
import healpy as hp
import pandas as pd

from deep_pm import increment_closure_v26 as closure
from deep_pm.io import digest, save_json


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
    save_json(registry / "private_full_coordinate_plan.json",
              {"cores": [{"core": "core", "source_receipt_sha256": "original"}]})
    with duckdb.connect(str(catalogue / "catalogue.duckdb")) as db:
        db.execute("create table accepted as select 8. as ra_deg,0. as dec_deg,? as pixel128",
                   [int(hp.ang2pix(128, 8., 0., lonlat=True))])
    states = [
        dict(member_key=str(i), ra=float(5+i), dec=0., mode="joint_multi_epoch", epoch=2015.5,
             pm_e=1., pm_n=2., se_e=3., se_n=2., span=10., flags=["test"], graph="graph",
             nsc_shape="point", ids=ids, status="finite_candidate")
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
