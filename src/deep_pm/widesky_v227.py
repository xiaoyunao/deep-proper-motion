"""All-A occupancy, density and scan support on the original equal-solid-angle sky mesh."""
import csv
import gzip
import hashlib
import json
from pathlib import Path

from matplotlib.colors import Normalize

from .paper_figures_v25 import STYLE, plt, np, sky, save
from .skyfig_v227 import _groups


def _registered(summary):
    """Only draw empty cells inside the signed v2.23 footprint."""
    grid = summary/'v223_area.csv.gz'
    receipt = json.loads((summary/'v223_area.json').read_bytes())
    if hashlib.sha256(grid.read_bytes()).hexdigest() != receipt['grid_sha256']:
        raise ValueError('v2.23 area mask changed')
    with gzip.open(grid, 'rt', newline='') as stream:
        rows = {int(r['cell']): float(r['registered20']) for r in csv.DictReader(stream)}
    if len(rows) != 43200:
        raise ValueError('incomplete registered footprint')
    return np.array([rows[k] > 0 for k in range(43200)])


def _data(area, registered):
    rows = area['cells']
    ix = np.array([r['cell'] for r in rows], dtype=int)
    if not np.array_equal(np.sort(ix), np.arange(43200)):
        raise ValueError('duplicated or missing equal-area cell')
    n, a, single = np.asarray([[r['n'], r['area'], r['single']] for r in rows], float).T
    whole = 180/np.pi/60
    if not np.all((single >= 0) & (single <= n) & (a >= 0) & (a <= whole + 1.e-9)):
        raise ValueError('invalid single-run numerator or occupied area')
    if n.sum() != 262_680_024:
        raise ValueError('incomplete A denominator')
    # Occupancy is a grid integral. A sliver can have sources but no sampled
    # area, or a positive sampled area with zero sources. Neither implies n/a
    # should be filled with counts from neighbouring cells.
    show = registered[ix] | (n > 0) | (a > 0)
    occupied = np.where(show, 100*a/whole, np.nan)
    density = np.divide(n, 1000*a, out=np.full(len(n), np.nan), where=a > 0)
    one = np.divide(100*single, n, out=np.full(len(n), np.nan), where=n > 0)
    ra = ix % 360 + .5
    dec = np.rad2deg(np.arcsin((ix//360+.5)/60-1))
    return ra, dec, occupied, density, one


def _footprint(area, out, registered):
    ra, dec, occupied, density, one = _data(area, registered)
    fig = plt.figure(figsize=(7.2, 10.6))
    panels = [(occupied, 100, 'viridis', 'Area occupied by A per equal-area cell (%)'),
              (density, 60, 'Spectral_r', r'A surface density ($10^3$ deg$^{-2}$)'),
              (one, 100, 'viridis', 'Fraction of A with a single SDSS run (%)')]
    for i, (values, upper, cmap, title) in enumerate(panels):
        y = .726 - i/3
        ax = fig.add_axes([.117, y, .786, .267], projection='mollweide')
        points = sky(ax, ra, dec, values, Normalize(0, upper), cmap, size=.8,
                     label_lat=-.65, paper_labels=True)
        # The default label crosses the equatorial source band. Keep it on the
        # empty southern arc, tangent to b=0 in the actual sky projection.
        for text in list(ax.texts):
            if text.get_text() == 'Galactic Plane':
                text.remove()
        for line in ax.lines:
            x, ygal = line.get_data()
            d = np.hypot(x-.50, ygal+.82)
            k = np.argmin(d)
            if d[k] < .3 and 0 < k < len(x)-1:
                lo, hi = ax.transData.transform([(x[j], ygal[j]) for j in (k-1, k+1)])
                angle = (np.degrees(np.arctan2(*(hi-lo)[::-1]))+90) % 180 - 90
                ax.annotate('Galactic Plane', (x[k], ygal[k]), xytext=(4, 6),
                            textcoords='offset points', rotation=angle, rotation_mode='anchor',
                            ha='center', va='center', color='#8347a0', fontsize=7)
                break
        cb = fig.colorbar(points, cax=fig.add_axes([.185, y-.018, .65, .009]),
                          orientation='horizontal', label=title,
                          extend='max' if np.any(values > upper+1.e-6) else 'neither')
        cb.ax.tick_params(labelsize=8, length=2)
        cb.set_ticks(np.arange(0, upper+1, 20 if upper == 100 else 10))
    save(fig, out, '01_footprint')


def draw(area, groups, outdir, summary):
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    with plt.rc_context({**STYLE, 'legend.fontsize': 8, 'axes.labelsize': 9, 'axes.titlesize': 10}):
        _footprint(area, out, _registered(Path(summary)))
        _groups(groups, out)
