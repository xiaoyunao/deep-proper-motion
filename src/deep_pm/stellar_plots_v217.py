"""Paper panels from public same-member angle and QSO magnitude summaries."""
import argparse
from pathlib import Path

from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedFormatter, FixedLocator, MaxNLocator

from .io import digest, save_json
from .paper_figures_v25 import STYLE, np, plt, read, save


FRAMES = {
    'J': ('J   Production', '#252525', 'o', ':'),
    'L': ('L   Local', '#12669e', '^', '--'),
    'T': ('T   Anchored', '#bc3229', 's', '-'),
}
PAIRS = {'QQ': 'QSO × QSO', 'Qgal': 'QSO × Galaxies', 'QGaia': 'QSO × Gaia stars'}
PM = r'(mas yr$^{-1}$)'
PM2 = r'(mas$^2$ yr$^{-2}$)'


def legend(fig):
    handles = [Line2D([], [], color=c, marker=m, ls=ls, label=text, lw=1.12, ms=4)
               for text, c, m, ls in FRAMES.values()]
    fig.legend(handles=handles, loc='upper center', frameon=False, fontsize=10,
               ncol=len(handles), columnspacing=2.1, handletextpad=.55)


def curves(ax, x, y, modes, start=0, ci=None):
    for j, f in enumerate(modes):
        if j < start:
            continue
        _, c, m, ls = FRAMES[f]
        xx = x
        if ci is not None:
            # Only offset points on the logarithmic separation axis, for legibility.
            xx = x * 1.105**(j - (len(modes) - 1)/2)
            show = np.isfinite(y[:, j])
            ax.vlines(xx[show], ci[show, j, 0], ci[show, j, 1], color=c, lw=.77)
        ax.plot(xx, y[:, j], color=c, marker=m, ls=ls, ms=(3.8, 5.2, 3.1)[j], lw=1.08,
                mec='white', mew=.33, zorder=3)


def angular_data(report):
    """Exclude the last pooled scale. Use paired intervals, not separate errors in quadrature."""
    modes = ''.join(report['methods'])
    if modes != 'JLT':
        raise ValueError('Require signed J,L,T order with J as the paired baseline')
    edges = np.asarray(report['edges'], float)
    x = np.sqrt(edges[1:] * edges[:-1])
    x[0] = edges[1]/2
    out = {}
    for key in PAIRS:
        z = report['pairs'].get(key, {})
        if not z.get('possible'):
            continue
        b = z['errors']['origin']['bins']
        raw = np.asarray(z['raw'][:-1], float)
        ci, delta = (np.asarray(b[k], float) for k in ('ci', 'delta'))
        n, groups = np.asarray(z['n'][:-1]), np.asarray(b['groups'])
        if (raw.shape != (len(x), len(modes)) or ci.shape != raw.shape + (2,)
                or delta.shape != ci.shape or groups.shape != x.shape or n.shape != x.shape):
            raise ValueError('Angular bin shape mismatch')
        ok = ((n >= 50) & (groups >= 5) & np.isfinite(raw).all(axis=1)
              & np.isfinite(ci).all(axis=(1, 2)) & np.isfinite(delta[:, 1:]).all(axis=(1, 2)))
        if ok.sum() < 3:
            continue
        same = np.where(ok[:, None], raw, np.nan)
        out[key] = (same, ci, same - same[:, :1], delta, ok)
    if not out:
        raise ValueError('No supported angular series')
    return x, out


def angular(report, output, stem):
    x, panels = angular_data(report)
    fig, axes = plt.subplots(2, len(panels), squeeze=False, sharex=True, sharey='row',
                             figsize=(max(4.2, 2.42*len(panels)+.64), 4.75))
    fig.subplots_adjust(left=.106, right=.982, top=.844, bottom=.104, wspace=.08, hspace=.08)
    manifest = dict(primary_deg=report['primary'], edges_deg=report['edges'], stage=report['stage'],
                    method_order=report['methods'], limits='>=50 pairs and >=5 origins; >=3 bins',
                    error='paired 95% delete-origin intervals; delta is signed, relative to J',
                    units='(mas/yr)^2', masks={})
    for col, (key, (y, ci, dy, delta, keep)) in enumerate(panels.items()):
        a, b = axes[:, col]
        a.set_title(PAIRS[key], fontsize=10, pad=5)
        for ax in (a, b):
            ax.set_xscale('log')
            ax.set_xlim(.017, 11.6)
            ax.axvspan(*report['primary'], color='#f0eee7', lw=0)
            ax.axhline(0, color='.42', lw=.6, ls='--')
            ax.xaxis.set_major_locator(FixedLocator([.03, .1, .3, 1, 3, 10]))
            ax.xaxis.set_major_formatter(FixedFormatter(['0.03', '0.1', '0.3', '1', '3', '10']))
            ax.yaxis.set_major_locator(MaxNLocator(6))
            ax.tick_params(which='both', labelsize=8, top=True, right=True)
        curves(a, x, y, report['methods'], ci=ci)
        curves(b, x, dy, report['methods'], start=1, ci=delta)
        b.set_xlabel(r'$\theta$ (deg)')
        z = report['pairs'][key]
        manifest['masks'][key] = dict(shown=keep.tolist(), pairs=z['n'][:-1],
                                      groups=z['errors']['origin']['bins']['groups'],
                                      pooled_pairs=z['n'][-1])
    axes[0, 0].set_ylabel(r'$C(\theta)$ ' + PM2)
    axes[1, 0].set_ylabel(r'$C(\theta)-C_{\rm J}(\theta)$ ' + PM2)
    legend(fig)
    save(fig, output, stem)
    return manifest


def qso_data(report):
    """Read exact component percentiles and *radial* P68. Never derive P68 from projections."""
    modes = ''.join(report['modes'])
    if modes != 'JLT':
        raise ValueError('Expected paired J,L,T density')
    q = report.get('density', {}).get('QSO', {})
    rows = [a for a in q.get('trend', []) if a['n'] >= 20]
    if len(rows) < 4:
        raise ValueError('Need four supported QSO bins')
    x = np.arange(20.125, 23.5, .25)
    quantiles = np.full((len(x), 3, len(modes), 2), np.nan)
    p68 = np.full((len(x), len(modes)), np.nan)
    counts = np.zeros(len(x), int)
    for z in rows:
        i, = np.flatnonzero(np.isclose(x, z['r']))
        p = np.asarray(z['pct'], float)
        r = np.asarray(z.get('p68'), float)
        if (counts[i] or p.shape != quantiles.shape[1:] or r.shape != p68.shape[1:]
                or not np.isfinite(p).all() or not np.isfinite(r).all()
                or (np.diff(p, axis=0) < 0).any() or (r < 0).any() or r[0] == 0):
            raise ValueError('Missing or invalid paired percentiles or radial P68')
        counts[i], quantiles[i], p68[i] = z['n'], p, r
    h = np.asarray(q['h'])
    if (h.shape != (len(modes), 2, len(q['x'])-1, len(q['y'])-1)
            or not np.isfinite(h).all() or (h < 0).any() or counts.sum() > q['n']
            or (h.sum(axis=(-2, -1)) > q['n']).any()):
        raise ValueError('QSO histogram shape or totals disagree')
    return x, counts, h[-1], quantiles, p68


def qso(report, output, stem):
    x, counts, h, p, p68 = qso_data(report)
    z = report['density']['QSO']
    modes = report['modes']
    y = p[:, 1]
    w = .5 * (p[:, 2] - p[:, 0])
    gain = 100 * (1 - p68/p68[:, :1])
    fig = plt.figure(figsize=(7.5, 7.05))
    outer = fig.add_gridspec(2, 1, height_ratios=[3, 1], hspace=.18,
                            left=.116, right=.915, top=.883, bottom=.082)
    grid = outer[0].subgridspec(3, 2, height_ratios=[2.7, 1.18, 1.04], hspace=.05, wspace=.09)
    bottom = outer[1].subgridspec(1, 2, wspace=.32)
    norm = LogNorm(1, max(2, int(h.max())))
    bound = max(1., np.ceil(1.1*np.nanmax(np.abs(y))*2)/2)
    width = np.ceil(1.1*np.nanmax(w))
    for j, label in enumerate((r'$\mu_{\alpha *}$', r'$\mu_\delta$')):
        a, b, c = [fig.add_subplot(grid[k, j]) for k in range(3)]
        a.set_title('QSO   ' + label, fontsize=11, pad=4)
        im = a.pcolormesh(z['x'], z['y'], h[j].T, norm=norm, cmap='Spectral_r',
                          rasterized=True)
        a.axhline(0, color='.35', lw=.6, ls='--')
        a.vlines(x, p[:, 0, -1, j], p[:, 2, -1, j], color='k', lw=.8)
        a.scatter(x, y[:, -1, j], s=20, color='#bd1729', edgecolor='white',
                  lw=.4, marker='^', zorder=4)
        a.set_ylim(z['y'][0], z['y'][-1])
        b.axhspan(-.3, .3, color='#f0eee7', lw=0)
        b.axhline(0, color='.45', lw=.6, ls='--')
        curves(b, x, y[:, :, j], modes)
        curves(c, x, w[:, :, j], modes)
        b.set_ylim(-bound, bound)
        c.set_ylim(0, width)
        for ax in (a, b, c):
            ax.set_xlim(20, 23.5)
            ax.tick_params(which='both', labelsize=8, top=True, right=True,
                           labelbottom=(ax is c), labelleft=(j == 0))
            if ax is not a:
                ax.yaxis.set_major_locator(MaxNLocator(4, prune='both'))
        if not j:
            for ax, text in zip((a, b, c), ('T residual', 'Median', r'$\sigma_{68}$')):
                ax.set_ylabel(text+'\n'+PM, fontsize=9)
    cb = fig.add_axes([.929, a.get_position().y0, .014, a.get_position().height])
    fig.colorbar(im, cax=cb, label='N per bin')
    cb.tick_params(labelsize=8)
    a, b = [fig.add_subplot(bottom[j]) for j in range(2)]
    curves(a, x, p68, modes)
    a.set_ylim(bottom=0)
    a.set_ylabel(r'Radial $P_{68}$'+'\n'+PM, fontsize=9)
    b.axhline(0, color='.45', lw=.65, ls='--')
    curves(b, x, gain, modes, start=1)
    b.set_ylabel('Improvement\nvs. J (%)', fontsize=9)
    for ax in (a,b):
        ax.set_xlim(20, 23.5)
        ax.yaxis.set_major_locator(MaxNLocator(5))
        ax.tick_params(which='both', labelsize=8, top=True, right=True)
        ax.set_xlabel(r'Observed source $r$ (mag)')
    legend(fig)
    save(fig, output, stem)
    return dict(stage=report['stage'], sample='strict joint_multi_epoch QSOs in zone 3',
                range_r=[20., 23.5], denominator=z['n'], density_mode='T', methods=list(modes),
                shown_by_axis=h.sum(axis=(1, 2)).tolist(), count_scale=[1, norm.vmax],
                colour='Spectral_r LogNorm',
                density_bins=[len(z['x'])-1, len(z['y'])-1], pm_range=[z['y'][0],z['y'][-1]],
                trend='all members including overflow; bars P16–P84, sigma68=(P84-P16)/2',
                median_band_mas_per_yr=[-.3, .3], gain='100*(1-radial P68/production P68)',
                threshold=20, trend_centres=x.tolist(), counts_shown=counts.tolist())


def render(stage, root=Path('results/summary'), output=Path('figures/v217')):
    output.mkdir(parents=True, exist_ok=True)
    manifest = dict(stage=stage, code=digest(Path(__file__)), inputs={})
    with plt.rc_context(STYLE):
        for kind, stem, draw in (('spatial','02_angular',angular), ('metrics','03_qso',qso)):
            src = root / f'v217_{kind}_{stage}.json'
            report = read(src)
            if report.get('stage') != stage:
                raise ValueError('Figure inputs must be from the requested stage')
            manifest['inputs'][kind] = digest(src)
            manifest[stem] = draw(report, output, f'{stem}_{stage}')
    save_json(output/f'plots_{stage}.json', manifest)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stage', default='fresh', choices=('dev','new','fresh'))
    parser.add_argument('--root', type=Path, default=Path('results/summary'))
    parser.add_argument('--output', type=Path, default=Path('figures/v217'))
    render(**vars(parser.parse_args()))
