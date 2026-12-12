import pandas as pd
import pytest

from deep_pm.dcr_availability import fit_funnel, run_fold


def test_single_missing_bin_preserves_the_gate_where_support_vanishes():
    run = next(str(i) for i in range(100) if run_fold(str(i)) == 0)
    rows = []
    for i in (21, 22):
        for model in ("native/base", "native/DCR"):
            rows.append(dict(core="a", slot=i, sample="QSO", run=run, model=model, mag=i + .5,
                             is_joint_multi=True, chromatic_visits=int(i == 21 and model == "native/DCR")))
    frame = pd.DataFrame(rows)
    counts = {(r["stage"], r["source_r_min"]): r["rows"] for r in fit_funnel(frame)}
    assert counts["joint", 22] == 1 and counts["chromatic", 22] == 0
    assert counts["held_run", 21] == 1 and counts["held_run", 22] == 0
    frame.loc[0, "mag"] = 22.4
    with pytest.raises(ValueError, match="eligibility"):
        fit_funnel(frame)
