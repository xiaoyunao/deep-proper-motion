"""Per-pixel PM statistics for the signed T catalogue. Outputs contain no source rows."""
import argparse
import hashlib
import json
import os
from pathlib import Path

for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"

import healpy as hp
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from astropy.stats import sigma_clip

RELEASE = "2ff18ee3bab1cd3da56ba26ff2d546a1869c5ac5bed87e5dc3c867b1ca1ecffa"
CENSUS = "ebfa3daa4604d9dab7935cd45fcd2aade7f19edf1679b60223fabe035f90c88e"
SKY = "ff814bcefe2f5b80b660bb3cc48e73d117a4b6d2ce4076f80d712000b8e3bea0"
ZP = "b33d8ab4661c0f4642740fdc67e0eb48ff98e8b8eb51e27507b8bb99f9900ba4"
BASE = "physical_id ra_deg dec_deg r E N".split()
LIMIT = 10


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def qso(root):
    path = root / "v2.28/census/qso.parquet"
    require(digest(path) == CENSUS, "QSO census differs from v2.29")
    return pd.read_parquet(path, columns=BASE, use_threads=False)


def strict_mask(a, labels):
    pos = labels.index.get_indexer(a.physical_id)
    require((pos >= 0).all(), "Missing historical labels")
    check = labels.iloc[pos]
    require(check.role.eq("galaxy").all() and not check.spec.any(), "Role mismatch")
    exclude = check[["trained", "reserve", "seen25", "seen26"]].to_numpy(bool).any(axis=1)
    exclude |= a[["competition", "reference_used"]].fillna(True).to_numpy(bool).any(axis=1)
    require(a.held[~exclude].fillna(False).all(), "Strict galaxies outside held sample")
    return ~exclude


def galaxies(root):
    from deep_pm.catalogue_v227 import Catalogue
    from deep_pm.widescore_v227 import _roles
    cat = Catalogue(root / "v2.27/release.json")
    require(cat.signature == RELEASE and len(cat.records) == 2266, "Release mismatch")
    labels, _ = _roles(root)
    require(labels.index.is_unique, "Nonunique historical labels")
    cols = BASE + "historical_role spec competition reference_used held".split()
    out = []
    for i, key in enumerate(sorted(cat.records), 1):
        f = pq.ParquetFile(cat.bound(key))
        for batch in f.iter_batches(columns=cols, batch_size=65536, use_threads=False):
            role = pc.equal(batch.column("historical_role"), "galaxy")
            spec = batch.column("spec")
            candidates = batch.filter(pc.and_(role, pc.invert(spec)))
            if candidates.num_rows:
                a = candidates.to_pandas(use_threads=False)
                out.append(a.loc[strict_mask(a, labels), BASE].copy())
        cat.bound(key)
        if i % 100 == 0:
            print("Signed partitions read", i, flush=True)
    return pd.concat(out, ignore_index=True)


def stats(x):
    # Standard deviations use the mean of the retained values, ddof=0.
    m = np.median(x)
    z = sigma_clip(x, sigma=3, cenfunc="median", stdfunc="std", maxiters=5, masked=False)
    clipped = [len(z), np.median(z), z.std()] if len(z) >= LIMIT else [np.nan] * 3
    return m, x.std(), 1.4826 * np.median(np.abs(x - m)), *clipped


def summarize(frame, pop):
    require(frame.physical_id.notna().all() and frame.physical_id.is_unique, "Duplicate or missing ID")
    ra, dec, r, E, N = (frame[c].to_numpy(dtype=float, na_value=np.nan) for c in BASE[1:])
    require(all(np.isfinite(k).all() for k in (ra, dec, E, N)), "Invalid position or PM")
    cell = hp.ang2pix(32, ra, dec, lonlat=True, nest=False)
    bands = {"all": np.ones(len(r), bool), "16_21p5": (16 < r) & (r < 21.5),
             "21": (r >= 21) & (r < 22), "22": (r >= 22) & (r < 23)}
    names = ["median", "std", "nmad", "clip_n", "clip_median", "clip_std"]
    rows, counts = [], {}
    for band, mask in bands.items():
        ids = np.flatnonzero(mask)
        idx = ids[np.argsort(cell[ids], kind="stable")]
        cells, starts, n = np.unique(cell[idx], return_index=True, return_counts=True)
        counts[band] = dict(parent=len(ids), mapped=int(n[n >= LIMIT].sum()), cells=int((n >= LIMIT).sum()))
        for k, start, size in zip(cells, starts, n):
            if size < LIMIT:
                continue
            sel = idx[start:start + size]
            row = dict(pop=pop, band=band, cell=int(k), n=int(size))
            for name, e, d in zip(names, stats(E[sel]), stats(N[sel])):
                row[name + "E"], row[name + "N"] = e, d
            rows.append(row)
    return pd.DataFrame(rows), counts


def verify(t, pop, totals, sky, ref):
    key = "spec" if pop == "QSO" else "strict_held"
    goal = 2325668 if pop == "QSO" else 2608461
    require(totals["all"]["parent"] == goal, "Population count mismatch")
    expect = sky.loc[sky[key] >= LIMIT].set_index("cell")[key].sort_index()
    got = t[t.band == "all"].set_index("cell").n.sort_index()
    pd.testing.assert_series_equal(got, expect, check_dtype=False, check_names=False)
    if pop == "QSO":
        for band, n in (("21", 880774), ("22", 533185)):
            require(totals[band]["parent"] == n, "QSO magnitude count mismatch")
        a = ref[ref.layer == "all"].set_index(["band", "cell"]).sort_index()
        b = t[t.band.isin(["21", "22"])].set_index(["band", "cell"]).sort_index()
        pd.testing.assert_index_equal(a.index, b.index)
        np.testing.assert_array_equal(a.n, b.n)
        np.testing.assert_allclose(a[["E", "N"]], b[["medianE", "medianN"]], rtol=0, atol=1e-10)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, required=True, help="Parent of v2.27 and v2.28")
    ap.add_argument("--out", type=Path, required=True, help="New private output directory")
    ap.add_argument("--repo", type=Path, default=Path("."))
    ap.add_argument("--sample", choices=["qso", "galaxy", "both"], default="qso")
    args = ap.parse_args()
    require(__debug__ and os.environ.get("SLURM_JOB_ID"), "Use a compute allocation, with Python assertions on")
    os.umask(0o077)
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    sky_path = args.repo / "results/summary/v228/census/sky32.csv.gz"
    zp_path = args.repo / "results/plot_data/v229/03_geometry_sky_selection.csv.gz"
    require(digest(sky_path) == SKY and digest(zp_path) == ZP, "Public reference mismatch")
    sky = pd.read_csv(sky_path)
    ref = pd.read_csv(zp_path, dtype={"band": str})
    args.out.mkdir(mode=0o700, exist_ok=False)
    meta = dict(release=RELEASE, grid="HEALPix NSIDE 32 RING, ra_deg dec_deg, J2015.5",
                pm="T E=mu_alpha* N=mu_delta, mas/yr", min_n=LIMIT,
                bands=["all incl. missing r", "16<r<21.5", "21<=r<22", "22<=r<23"],
                dispersion="population std ddof=0, NMAD factor 1.4826",
                clip="each axis, median, std, 3 sigma, maxiters=5, suppress if retained n<10",
                script_sha256=digest(Path(__file__)), reference_sha256=[SKY, ZP], totals={})
    tables = []
    for pop, loader in (("QSO", qso), ("galaxy", galaxies)):
        if args.sample not in ("both", pop.lower()):
            continue
        if pop == "QSO":
            meta["qso_sha256"] = CENSUS
        t, totals = summarize(loader(args.root), pop)
        verify(t, pop, totals, sky, ref)
        meta["totals"][pop] = totals
        tables.append(t)
        print(pop, totals, flush=True)
    data = pd.concat(tables, ignore_index=True)
    path = args.out / "sky32_pm.csv.gz"
    data.to_csv(path, index=False, compression=dict(method="gzip", mtime=0), float_format="%.14g")
    meta["data_sha256"] = digest(path)
    (args.out / "sky32_pm.json").write_text(json.dumps(meta, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
