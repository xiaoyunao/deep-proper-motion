import numpy as np

from deep_pm.selection_semantics import survey_shapes, time_exit


def test_native_morphologies():
    d = survey_shapes(["SDSS","NSC","SDSS","NSC"],[6,.91,3,np.nan])
    assert d["nsc_class_star"]["invalid_count"] == 0
    assert d["nsc_class_star"]["unknown_fraction"] == .5
    assert d["sdss_type_counts"] == {"3":1,"6":1}
    assert survey_shapes(["SDSS"],[6])["nsc_class_star"]["total_count"] == 0


def test_sdss_only_time_support():
    survey = np.array(["SDSS","SDSS"])
    exp = ["SDSS:1","SDSS:2"]
    assert time_exit([],[],[],False) == "no_reference"
    assert time_exit(survey[:1],exp[:1],[2001.],True) == "one_supported_detection"
    assert time_exit(survey,exp,[2001.,2001.],True) == "one_distinct_epoch"
    assert time_exit(survey,exp,[2001.,2004.],False) == "sdss_only_policy"
    assert time_exit(survey,exp,[2001.,2004.],True) is None
