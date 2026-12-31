"""Matched QSO maps for Xiao et al. (2025) and T. Aggregates only, no catalogue refit."""
import argparse
import importlib.util
import json
import os
from pathlib import Path

from export_sky import CENSUS, RELEASE, LIMIT, digest, require, hp, np, pa, pd, sigma_clip

QUALITY = "7f3e6be6c2b11354a42e03eb7a995ffd1f09764e28c8238a3d50341d239f244f"
REFERENCE = "d232aef1950090d51796a66fc44229b7a04b741cc6387f7f9d1cbcf386efff4f"
PAIRS = "790e00352d2d2c59853f5286b59d2c630535ee07ff4c6c2afe7078dcbb511509"
XY = {"X": ["xiao_pm_e", "xiao_pm_n"], "T": ["E", "N"]}


def load(root, repo):
    # Reuse v2.28 identity and role checks. Project only the columns needed for this export.
    module = repo / "scripts/v228/v228_pairs.py"
    require(digest(module) == PAIRS, "Check the pinned v2.28 pair reader")
    spec = importlib.util.spec_from_file_location("v228_pairs", module)
    vp = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(vp)
    qpath = root / "v2.28/census/qso.parquet"
    xpath = root / "v2.23/private_quality_frozen.parquet"
    inputs = (qpath, xpath)
    before = [vp.stamp(p) for p in inputs]
    require([digest(p) for p in inputs] == [CENSUS, QUALITY], "Input mismatch")
    base = "physical_id pm_e pm_n r passes ra_deg dec_deg".split()
    q = pd.read_parquet(qpath, columns=base + "E N spec clean_spec fresh fresh_point".split(),
                        use_threads=False)
    old = pd.read_parquet(xpath, columns=base + XY["X"], use_threads=False,
                          filters=[("spec", "=", True), ("mode", "=", "joint_multi_epoch"),
                                   ("scan_zone", "=", 3)])
    require(before == [vp.stamp(p) for p in inputs], "Inputs changed during read")
    paired = vp.align(q, old, full=True)
    require(int(paired.matched.sum()) == 1611231, "Pair count mismatch")
    return paired.loc[paired.matched, ["ra_deg", "dec_deg", "r", *XY["X"], *XY["T"]]]


def clip_stats(v):
    return [len(v), np.median(v), v.std()] if len(v) >= LIMIT else [np.nan] * 3


def axis_stats(pair):
    # Rows X, T. Columns are the same physical IDs in the same order.
    accepted = ~np.ma.getmaskarray(sigma_clip(pair, sigma=3, cenfunc="median",
                                 stdfunc="std", axis=1, maxiters=5, masked=True))
    common = accepted.all(axis=0)
    for v, ok in zip(pair, accepted):
        m = np.median(v)
        yield (m, v.std(), 1.4826*np.median(np.abs(v - m)),
               *clip_stats(v[ok]), *clip_stats(v[common]))


def summarize(pairs, reference=None):
    ra, dec, r = (pairs[k].to_numpy(float) for k in ["ra_deg", "dec_deg", "r"])
    cell = hp.ang2pix(32, ra, dec, lonlat=True, nest=False)
    xy = np.stack([pairs[XY[k]].to_numpy(float).T for k in ("X", "T")])
    require(np.isfinite(xy).all(), "Non-finite paired measurement")
    bins = {"all": np.ones(len(r), bool), "16_21p5": (16 < r) & (r < 21.5),
            "21": (21 <= r) & (r < 22), "22": (22 <= r) & (r < 23),
            "21_23": (21 <= r) & (r < 23)}
    names = "median std nmad clip_n clip_median clip_std joint_n joint_median joint_std".split()
    rows, counts = [], {}
    for band, mask in bins.items():
        ids = np.flatnonzero(mask)
        if reference is not None and band in reference["rows"]:
            ref = reference["rows"][band]["paired"]
            require(len(ids) == ref["n"], "Incorrect pair count for " + band)
            for j, k in enumerate(("X", "T")):
                z = xy[j][:, ids]
                center = np.median(z, axis=1)
                nmad = 1.4826*np.median(np.abs(z - center[:, None]), axis=1)
                for name, values in [("median", center), ("std_pop", z.std(axis=1)), ("nmad", nmad)]:
                    np.testing.assert_allclose(values, ref[k][name], atol=1e-8, rtol=0)
        idx = ids[np.argsort(cell[ids], kind="stable")]
        cells, starts, n = np.unique(cell[idx], return_index=True, return_counts=True)
        counts[band] = dict(parent=len(ids), mapped=int(n[n >= LIMIT].sum()), cells=int((n >= LIMIT).sum()))
        for k, start, size in zip(cells, starts, n):
            if size < LIMIT:
                continue
            sel = idx[start:start + size]
            stats_e = axis_stats(xy[:, 0, :][:, sel])
            stats_n = axis_stats(xy[:, 1, :][:, sel])
            for method, e, d in zip(("X", "T"), stats_e, stats_n):
                row = dict(method=method, band=band, cell=int(k), n=int(size))
                for name, u, v in zip(names, e, d):
                    row[name + "E"], row[name + "N"] = u, v
                rows.append(row)
    return pd.DataFrame(rows), counts


def verify(table, reference):
    for band in ["21", "22"]:
        r = reference["rows"][band]["map_paired"]["32"]
        ref = pd.DataFrame(r["values"], columns=r["columns"]).set_index("ring32").sort_index()
        for method in ["X", "T"]:
            t = table[(table.band == band) & (table.method == method)].set_index("cell").sort_index()
            np.testing.assert_array_equal(t.index, ref.index)
            np.testing.assert_array_equal(t.n, ref.n)
            np.testing.assert_allclose(t[["medianE", "medianN"]],
                                       ref[[method + "_E", method + "_N"]], rtol=0, atol=1e-10)
    keys = ["band", "cell"]
    support = ["n", "joint_nE", "joint_nN"]
    x, t = [table[table.method == k].set_index(keys)[support].sort_index() for k in ("X", "T")]
    require(x.index.is_unique and t.index.is_unique, "Duplicate cell")
    pd.testing.assert_frame_equal(x, t)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--repo", type=Path, default=Path("."))
    args = parser.parse_args()
    require(__debug__ and os.environ.get("SLURM_JOB_ID"), "Use an active compute allocation")
    os.umask(0o077)
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    path = args.repo / "results/summary/v228/paired_main.json"
    require(digest(path) == REFERENCE, "Incorrect reference file")
    reference = json.loads(path.read_bytes())
    args.out.mkdir(mode=0o700, exist_ok=False)
    table, totals = summarize(load(args.root, args.repo), reference)
    verify(table, reference)
    data = args.out / "paired_sky32_pm.csv.gz"
    table.to_csv(data, index=False, float_format="%.14g", compression=dict(method="gzip", mtime=0))
    meta = dict(release=RELEASE, qso_sha256=CENSUS, quality_sha256=QUALITY, pairs_reader_sha256=PAIRS,
                script_sha256=digest(Path(__file__)), common_code_sha256=digest(Path(__file__).with_name("export_sky.py")),
                reference_sha256=REFERENCE, data_sha256=digest(data), totals=totals,
                grid="HEALPix NSIDE 32 RING, frozen J2015.5 ra_deg dec_deg", min_n=LIMIT,
                sample="joint_multi_epoch scan_zone 3 spec=True; both X components finite; paired by physical_id",
                bands=["all", "16<r<21.5", "21<=r<22", "22<=r<23", "21<=r<23"],
                PM="X Xiao et al. 2025 and T; E=mu_alpha*, N=mu_delta, mas/yr",
                raw="same IDs on both methods, population std ddof=0, NMAD factor 1.4826",
                clip="independent per method and axis, median/std 3 sigma, maxiters=5, hide if <10",
                joint="per axis intersection of both masks, no reclipping, hide if <10")
    (args.out / "paired_sky32_pm.json").write_text(json.dumps(meta, indent=2, allow_nan=False) + "\n")
    print(totals)


if __name__ == "__main__":
    main()
