import json

import pandas as pd
import pytest
from scipy.spatial import cKDTree

from deep_pm import footprint_qso_v24 as qso
from deep_pm.io import digest


@pytest.mark.parametrize("row", ["", "1,0,0,2,3,1,1,365\n"])
def test_spectral_cache_preserves_header_only_and_populated_inputs(tmp_path, monkeypatch, row):
    source=tmp_path / "source"
    source.mkdir()
    manifest=source / "run_manifest.json"
    manifest.write_text("{}")
    (source / "official_nsc.csv").write_text("id,ra,dec,pmra,pmdec,pmraerr,pmdecerr,deltamjd\n"+row)
    monkeypatch.setattr(qso, "_TREE", cKDTree([[1.,0.,0.]]))
    entry=dict(core="one", source=str(source), source_receipt_sha256=digest(manifest))
    task=entry,tmp_path,tmp_path,"plan","spectra"
    qso.per_core(task)
    shard=tmp_path / "inputs/one"
    matched=pd.read_parquet(shard/"nsc.parquet")
    assert matched.external.tolist()==(["1"] if row else [])
    assert matched.valid.all()
    if row:
        proof=shard/"receipt.json"
        old=json.loads(proof.read_text())
        old["ticket"]["implementation"]=qso._PRE_EMPTY_SCHEMA
        proof.write_text(json.dumps(old))
        qso.per_core(task)
        old["ticket"]["spectra"]="changed"
        proof.write_text(json.dumps(old))
        with pytest.raises(ValueError,match="Changed post-freeze"):
            qso.per_core(task)
