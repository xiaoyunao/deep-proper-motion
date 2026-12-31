"""Synthetic tests of paired cell statistics. No NERSC or catalogue required."""
import unittest
import export_pair as ep
from export_pair import np, pd, hp


class PairedTests(unittest.TestCase):
    def test_clipping(self):
        v = np.tile(np.arange(40, dtype=float), (2, 1))
        v[0, 0], v[1, 1] = 2000, -1000
        x, t = list(ep.axis_stats(v))
        self.assertGreater(x[1], t[1])
        self.assertEqual(x[3], 39)
        self.assertEqual(t[3], 39)
        self.assertEqual(x[6], 38)
        self.assertEqual(t[6], 38)
        np.testing.assert_allclose(x[6:], t[6:])
        self.assertNotEqual(x[5], t[5])
        self.assertEqual(x[-1], np.arange(2, 40).std())

    def test_pair(self):
        cells = np.repeat([50, 70, 200], [12, 20, 9])
        ra, dec = hp.pix2ang(32, cells, lonlat=True)
        v = np.arange(len(cells), dtype=float)
        frame = pd.DataFrame(dict(ra_deg=ra, dec_deg=dec, r=np.repeat([21., 22., 21.], [12, 20, 9]),
                                  xiao_pm_e=v, xiao_pm_n=-2*v, E=v/2, N=-v))
        # The nine-object pixel must remain absent in every release row.
        t, totals = ep.summarize(frame.sample(frac=1, random_state=8))
        self.assertEqual(totals["21_23"], dict(parent=41, cells=2, mapped=32))
        ref = dict(rows={})
        for band, k, n, m in [("21", 50, 12, 5.5), ("22", 70, 20, 21.5)]:
            ref["rows"][band] = {"map_paired": {"32": dict(
                columns="ring32 n X_E X_N T_E T_N".split(), values=[[k, n, m, -2*m, m/2, -m]])}}
        ep.verify(t, ref)
        q = t[t.band == "21"].set_index("method")
        self.assertAlmostEqual(q.loc["X", "stdE"], 2*q.loc["T", "stdE"])
        self.assertAlmostEqual(q.loc["X", "nmadN"], 2*q.loc["T", "nmadN"])
        t.loc[t.band == "22", "medianE"] += 1
        with self.assertRaises(AssertionError):
            ep.verify(t, ref)


if __name__ == "__main__":
    unittest.main()
