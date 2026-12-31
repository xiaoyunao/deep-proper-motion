"""Local unit tests. No private data, no network or job allocation required."""
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from types import SimpleNamespace
import sys

import export_sky as ex
from export_sky import np, pd, hp


def frame():
    p = np.repeat([100, 200, 300, 400, 500, 600], [30, 10, 9, 10, 10, 11])
    ra, dec = hp.pix2ang(32, p, lonlat=True)
    r = np.repeat([21., 22., 23., 16., 21.5, np.nan], [30, 10, 9, 10, 10, 11])
    r[0:12] = 20.
    E = np.ones(len(r))
    E[0] = 100.
    return pd.DataFrame(dict(physical_id=np.arange(len(r)), ra_deg=ra, dec_deg=dec, r=r, E=E, N=-E*2))


class TestExport(unittest.TestCase):
    def test_stats(self):
        t, counts = ex.summarize(frame(), "QSO")
        self.assertEqual(counts["all"], dict(parent=80, mapped=71, cells=5))
        self.assertEqual(counts["16_21p5"]["parent"], 30)
        self.assertEqual(counts["21"]["parent"], 28)
        self.assertEqual(counts["22"]["parent"], 10)
        q = t[(t.band == "all") & (t.cell == 100)].iloc[0]
        self.assertEqual(q.medianN, -2)
        self.assertEqual(q.clip_nE, 29)
        self.assertEqual(q.clip_medianE, 1)
        self.assertEqual(q.clip_stdN, 0)
        self.assertAlmostEqual(q.stdE, np.std([1.] * 29 + [100.]))
        self.assertAlmostEqual(q.nmadE, 0)
        self.assertEqual(q.stdN, q.stdE*2)
        self.assertTrue(np.isnan(ex.stats(np.r_[np.ones(9), 20.])[-1]))
        with self.assertRaises(ValueError):
            ex.summarize(pd.concat([frame(), frame()]), "QSO")

    def test_private_galaxy_pipeline(self):
        a = frame().assign(historical_role="galaxy", spec=False, competition=False,
                           held=True, reference_used=False)
        labels = pd.DataFrame(index=a.physical_id)
        labels["role"], labels["spec"] = "galaxy", False
        a.loc[0, "spec"] = a.loc[1, "competition"] = a.loc[2, "reference_used"] = True
        a.loc[3, "historical_role"] = "test"
        for i, k in enumerate(["trained", "reserve", "seen25", "seen26"], 4):
            labels[k] = False
            labels.loc[i, k] = True
        with TemporaryDirectory(dir=Path(__file__).parent) as tmp:
            file = Path(tmp) / "mock.parquet"
            a.to_parquet(file, index=False)
            cat = SimpleNamespace(records=["one"]*2266, signature=ex.RELEASE, bound=lambda _: file)
            mocked = {"deep_pm": SimpleNamespace(), "deep_pm.catalogue_v227": SimpleNamespace(Catalogue=lambda _: cat),
                      "deep_pm.widescore_v227": SimpleNamespace(_roles=lambda _: (labels, {}))}
            with patch.dict(sys.modules, mocked), patch.object(ex, "sorted", lambda _: ["one"], create=True):
                selected = ex.galaxies(Path(tmp))
            np.testing.assert_array_equal(selected.physical_id, np.arange(8, len(a)))


if __name__ == "__main__":
    unittest.main()
