from pathlib import Path
from unittest.mock import patch

import pandas as pd

from deep_pm import final_dcr_v27 as dcr
from deep_pm.full_coordinate_catalogue import member_key
from deep_pm.io import digest, read_summary, save_json


def test_increment_input_is_unchanged_after_nonempty_fit(tmp_path):
    core = "example"
    capsule = tmp_path/"v2.6/incremental/example.parquet"
    capsule.parent.mkdir(parents=True)
    identity = member_key(["NSC:1","SDSS:1"])
    pd.DataFrame([dict(member_key=identity,ids=["NSC:1","SDSS:1"],
                       groups=["a","b"],graph="g",pm_e=2.,pm_n=3.)]).to_parquet(capsule)
    before = digest(capsule)
    save_json(capsule.with_suffix(".json"),dict(sha256=before))
    input_ticket=tmp_path/"acquisition.json"
    save_json(input_ticket,{"source":"example"})
    entry=dict(source=str(tmp_path),core=core,source_receipt_sha256=digest(input_ticket))
    rows=pd.DataFrame([dict(slot=None,physical_id=identity,external_r=22.1,sample="QSO")])
    output=tmp_path/"trial"
    (output/"fits").mkdir(parents=True)
    result=pd.DataFrame([dict(core=core,sample="QSO",model="native/base")])
    with patch.object(dcr,"verify_directory",return_value=input_ticket), patch.object(dcr,"trial_models",return_value={}), patch.object(dcr,"fit_sources",return_value=result):
        saved=dcr.one((tmp_path,entry,rows,Path("unused"),output))
    assert saved == output/"fits/example.parquet"
    assert digest(capsule)==before
    assert read_summary(saved.with_suffix(".json"))["sha256"] == digest(saved)

