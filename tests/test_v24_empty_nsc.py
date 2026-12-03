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


def test_duplicate_positions_allow_one_float_step_only_with_stable_lookup():
    import numpy as np
    from deep_pm.footprint_qso_v24 import unique

    a = 120.0
    data = pd.DataFrame(dict(q=[1,1], external=["x","x"], ra=[a,a+np.spacing(360.)],
                             dec=1., valid=True, pm_e=1., pm_n=2., se_e=.5, se_n=.6,
                             separation=[.25,.25000000001]))
    audit = {}
    assert unique(data,True,audit).external.tolist()==["x"]
    assert audit["coordinate_roundoff_groups"]==1
    assert audit["maximum_ra_spread_deg"]==np.spacing(360.)
    for col, value in [("ra",np.nextafter(data.ra.iloc[1],np.inf)),("pm_e",1.00001)]:
        changed=data.copy()
        changed.loc[1,col]=value
        with pytest.raises(ValueError,match="Conflicting"):
            unique(changed,True)
    changed=data.copy()
    changed["separation"]=[1.,np.nextafter(1.,np.inf)]
    with pytest.raises(ValueError,match="radius"):
        unique(changed,True)
    other=data.iloc[[0]].assign(external="y",separation=.550000000005)
    with pytest.raises(ValueError,match="margin"):
        unique(pd.concat([data,other],ignore_index=True),True)
