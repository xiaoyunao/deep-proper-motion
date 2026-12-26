"""Gaia star pairs at matched visits. Inputs are positions in mas, never PMs."""
from pathlib import Path
import numpy as np
import pandas as pd

from .coordinate_metric import sky_basis
from .stellar_field_v217 import rotation
from .unified_model_v212 import clean

EDGES = np.array([0., .025, .05, .10, .20, .35, .50])
SEED = 218
CONTRASTS = {
    'sdss_group_run': ('APO/r', 0, 2, 'Same SDSS run and camcol', 'Different run'),
    'nsc_exposure_night': ('NSC', 0, 2, 'Same exposure', 'Different night'),
    'nsc_exposure_same_night': ('NSC', 0, 1, 'Same exposure', 'Other exposure that night'),
    'nsc_night': ('NSC', 1, 2, 'Other exposure that night', 'Different night')}
COLUMNS = ['raw', 'control', 'common', 'common_control', 'delta', 'common_delta', 'excess']


def _rotate(v, a, b):
    c, s = rotation(a, b)
    return np.stack([c[:, None]*v[:, :, 0]-s[:, None]*v[:, :, 1],
                     s[:, None]*v[:, :, 0]+c[:, None]*v[:, :, 1]], axis=2)


def _prepare(f, sdss):
    """Use the same star frame for every epoch before forming any contrasts."""
    f = f.sort_values(['sid', 'group'])
    sid = pd.factorize(f.sid)[0]
    group = pd.factorize(f.group)[0]
    epochs = f.group.str.rsplit(':', n=1).str[0] if sdss else f.night
    epoch = pd.factorize(epochs)[0]
    triad = sky_basis(f.ra_deg.to_numpy(float), f.dec_deg.to_numpy(float))
    centers = np.add.reduceat(triad[:, 0], np.r_[0, np.flatnonzero(np.diff(sid))+1])
    a, b, c = centers.T
    base = sky_basis(np.rad2deg(np.arctan2(b, a)), np.rad2deg(np.arctan2(c, np.hypot(a, b))))
    draw = np.stack(f.common.to_numpy()).reshape(len(f), 48, 2).astype(float)
    draw -= draw.mean(1, keepdims=True)
    # Dotting the 96 entries now gives the trace of the empirical cross covariance.
    draws = np.concatenate([f[['x','y']].to_numpy(float)[:, None], draw/np.sqrt(47)], axis=1)
    vectors = _rotate(draws, triad, base[sid])
    if not np.isfinite(vectors).all():
        raise ValueError('Non-finite position or reference perturbation')
    starts = np.r_[0, np.flatnonzero((np.diff(sid)!=0)|(np.diff(group)!=0))+1]
    if len(starts) < len(f):
        vectors = np.add.reduceat(vectors, starts, axis=0)/np.diff(np.r_[starts,len(f)])[:, None, None]
    return base, sid[starts], group[starts], epoch[starts], vectors


def _index(sid, code, v):
    """Return counts and sums of the partner visits in a group, epoch or all."""
    stride = int(code.max())+1
    key, inverse = np.unique(sid*stride+code, return_inverse=True)
    order = np.argsort(inverse, kind='stable')
    counts = np.bincount(inverse)
    sums = np.add.reduceat(v[order], np.r_[0, counts.cumsum()[:-1]], axis=0)

    def query(star, anchor):
        u = star*stride+code[anchor]
        idx = np.minimum(np.searchsorted(key, u), len(key)-1)
        ok = key[idx]==u
        return counts[idx]*ok, sums[idx]*ok[:, None, None]
    return query


def _draw_pairs(n, limit, rng):
    """Subsample unordered pairs uniformly, before any support or residual tests."""
    size = n*(n-1)//2
    seq = rng.choice(size, limit, replace=False) if size > limit else np.arange(size)
    starts = np.arange(n, dtype=np.int64)
    starts = starts*(starts-1)//2
    hi = np.searchsorted(starts, seq, side='right')-1
    return hi, seq-starts[hi]


def _pairs(f, limit, sdss, rng):
    """One row per unordered pair of stars and filter. Average both orientations."""
    base, sid, group, epoch, v = _prepare(f, sdss)
    heads = np.r_[0, np.bincount(sid).cumsum()]
    i, j = _draw_pairs(len(base), limit, rng)
    chord = np.linalg.norm(base[i, 0]-base[j, 0], axis=1)
    angle = np.rad2deg(2*np.arcsin(np.minimum(1., chord/2)))
    good = (angle>0)&(angle<EDGES[-1])
    account = dict(possible=len(base)*(len(base)-1)//2, sampled=len(i),
                   within=good.sum(), aliases=len(f)-len(v))
    if not good.any():
        return account, {}
    bins = np.searchsorted(EDGES, angle[good], side='right')-1
    i, j = i[good], j[good]
    a, b = np.r_[i,j], np.r_[j,i]
    span = heads[a+1]-heads[a]
    ends = span.cumsum()
    queries = [_index(sid, labels, v) for labels in (group, epoch, np.zeros_like(epoch))]
    use = [name for name, t in CONTRASTS.items() if (t[0]=='APO/r')==sdss]
    out = {name: np.zeros((len(i),5)) for name in use}
    # Limit temporary arrays even for hundreds of visits in a dense window.
    for lo in range(0, ends[-1], 8192):
        seq = np.arange(lo, min(lo+8192,ends[-1]))
        idx = np.searchsorted(ends,seq,side='right')
        partner = b[idx]
        anchor = seq-ends[idx]+heads[a[idx]+1]
        z = _rotate(v[anchor], base[a[idx]], base[partner])
        count, dot = [], []
        for query in queries:
            n, values = query(partner,anchor)
            count.append(n)
            dot.append(np.column_stack([np.einsum('ij,ij->i',z[:,0],values[:,0]),
                                        np.einsum('ijk,ijk->i',z[:,1:],values[:,1:])]))
        # Disjoint strata: same group, other group this epoch, other epoch.
        for h in (2,1):
            count[h] -= count[h-1]
            dot[h] -= dot[h-1]
        for name in use:
            p, q = CONTRASTS[name][1:3]
            ok = (count[p]>0)&(count[q]>0)
            if not ok.any():
                continue
            w = np.column_stack([dot[k][ok]/count[k][ok,None] for k in (p,q)])
            np.add.at(out[name], idx[ok]%len(i), np.c_[np.ones(len(w)), w])
    result = {}
    for name, rows in out.items():
        mask = rows[:,0]>0
        x, common, ctrl, cctrl = (rows[mask,1:]/rows[mask,:1]).T
        delta, pred = x-ctrl, common-cctrl
        values = np.column_stack([x, ctrl, common, cctrl, delta, pred, delta-pred])
        k = bins[mask]
        counts = np.bincount(k, minlength=len(EDGES)-1)
        anchors = np.bincount(k, weights=rows[mask,0], minlength=len(counts))
        sums = np.zeros((len(counts),len(COLUMNS)))
        np.add.at(sums,k,values)
        result[name] = np.column_stack([counts, anchors, sums])
    return account, result


def _summarize(data):
    selected = data[data[:,0]>0]
    n = len(selected)
    row = dict(origins=n, pair_filters=int(selected[:,0].sum()), anchors=int(selected[:,1].sum()))
    if n:
        means = selected[:,2:]/selected[:,:1]
        row.update(mean=means.mean(0), median=np.median(means,axis=0))
        if n>=5:
            draws = means[np.random.default_rng(SEED).integers(n,size=(480,n))]
            for tag, stat in [('mean',np.mean), ('median',np.median)]:
                row[tag+'_ci'] = np.percentile(stat(draws,axis=1), [2.5,97.5],axis=0).T
    return row


def run(df):
    """Matched angular diagnostics on T minus Gaia. No fitted offset is removed."""
    required = ['sid','origin','ra_deg','dec_deg','group','night','kind','x','y']
    if df[required].isna().any().any() or not np.isfinite(df[['ra_deg','dec_deg','x','y']]).all().all():
        raise ValueError('Invalid or missing visit identity, position or epoch')
    if 'sample' in df and not df['sample'].eq('test').all():
        raise ValueError('Gaia validation stars only')
    if 'physical_id' in df:
        keys = df[['sid','physical_id']].drop_duplicates()
        if keys.isna().any().any() or not all(keys[k].is_unique for k in keys):
            raise ValueError('Inconsistent physical identity')
    if df.groupby('sid',observed=True).origin.nunique().gt(1).any():
        raise ValueError('Cross-origin duplicate star')
    sd = df.kind.eq('APO/r')
    if not (sd==df.group.str.startswith('SDSS:')).all():
        raise ValueError('SDSS group / kind mismatch')
    if df.loc[~sd].groupby('group',observed=True).night.nunique().gt(1).any():
        raise ValueError('NSC exposure spans inconsistent night labels')
    rng = np.random.default_rng(SEED)
    cells = df.groupby(['origin','kind'], sort=True, observed=True)
    nstars = cells.sid.nunique().sum()
    observed = {}
    stack = {k:{} for k in CONTRASTS}
    for (origin,kind),f in cells:
        n = f.sid.nunique()
        if n<2:
            continue
        limit = max(1, min(50000, int(1_200_000*n/nstars), int(3_000_000*n/len(df))))
        info, results = _pairs(f,limit,kind=='APO/r',rng)
        rec = observed.setdefault(kind, dict(blocks=0, possible=0, sampled=0, within=0, aliases=0,
                                            matched={}))
        rec['blocks'] += 1
        for k,value in info.items():
            rec[k] += value
        for key, rows in results.items():
            rec['matched'][key] = rec['matched'].get(key,0)+int(rows[:,0].sum())
            stack[key].setdefault(origin,np.zeros_like(rows))[:] += rows
    stats = {}
    for k,groups in stack.items():
        d = np.array(list(groups.values())).reshape(-1,len(EDGES)-1,len(COLUMNS)+2)
        stats[k] = dict(arms=CONTRASTS[k][3:],bins=[_summarize(x) for x in d.transpose(1,0,2)],
                        primary=_summarize(d[:,2:].sum(axis=1)))
    return clean(dict(seed=SEED, units='mas^2', edges=EDGES, primary=[.05,.5], columns=COLUMNS,
                      visits=len(df), stars=df.sid.nunique(), origins=df.origin.nunique(),
                      by_kind=observed, comparisons=stats, reference_draws=48, bootstrap=480,
                      statistic='parallel-transported T minus Gaia EN dot, shared minus control; '
                      'common from synchronized centered draws / 47; excess = delta - common_delta',
                      matching='same two stars, origin, instrument and filter; fixed anchor, all eligible '
                      'anchors averaged per pair-filter, then equal origins; median of origin means',
                      limits='Marginal position products, not PM or a pure atmospheric term. '
                      'Intervals conditional on participating origins; common exposures can span origins.'))


def plot(stage, root=Path('results/summary'), output=Path('figures/v218')):
    """Render the matched positional-correlation contrast, with no visit access."""
    from .io import digest, save_json
    from .paper_figures_v25 import STYLE, plt, read, save
    from matplotlib.ticker import FixedLocator, FixedFormatter, MaxNLocator
    source = root/f'v218_pairs_{stage}.json'
    data = read(source)
    if data['columns']!=COLUMNS or data['edges']!=EDGES.tolist():
        raise ValueError('Pair schema changed')
    labels = {'sdss_group_run':'SDSS  ·  group − other run',
              'nsc_exposure_night':'NSC  ·  exposure − other night',
              'nsc_exposure_same_night':'NSC  ·  exposure − same night',
              'nsc_night':'NSC  ·  same night − other night'}
    manifest = dict(stage=stage,source=digest(source),code=digest(Path(__file__)),
                    edges_deg=EDGES.tolist(), units='mas^2',display='>=50 pair-filters and >=5 origins in >=3 bins',
                    estimator='median matched difference across origins; 95% bootstrap, fixed star pairs',
                    masks={})
    panels = {}
    for k in labels:
        rows = data['comparisons'][k]['bins']
        ok = np.array([z['pair_filters']>=50 and z['origins']>=5 for z in rows])
        manifest['masks'][k] = dict(shown=(ok & (ok.sum()>=3)).tolist(),
            origins=[z['origins'] for z in rows],pair_filters=[z['pair_filters'] for z in rows])
        if ok.sum()>=3:
            panels[k] = rows, ok
    output.mkdir(parents=True,exist_ok=True)
    stem = f'paired_positions_{stage}'
    if panels:
        with plt.rc_context(STYLE):
            cols = min(2,len(panels))
            height = (len(panels)+cols-1)//cols
            fig, axes = plt.subplots(height,cols,squeeze=False,figsize=(3.58*cols,2.49*height+.32),
                                     layout='constrained')
            x = np.sqrt(EDGES[1:]*EDGES[:-1])
            x[0] = EDGES[1]/2
            for index,(k,(rows,ok)) in enumerate(panels.items()):
                ax = axes.flat[index]
                ax.set_title(labels[k],fontsize=10)
                ax.set_xscale('log')
                ax.set_xlim(.009,.52)
                ax.axhline(0,ls=':',lw=.6,color='.35')
                for col,color,marker,ls,label,factor in [
                        (4,'#b32c29','^','-','Observed',.965),
                        (5,'#165588','o','--','Shared calibration',1.035)]:
                    y = [z['median'][col] if valid else np.nan for z,valid in zip(rows,ok)]
                    ci = np.array([z['median_ci'][col] for z,valid in zip(rows,ok) if valid])
                    ax.vlines(x[ok]*factor,ci[:,0],ci[:,1],color=color,lw=.82)
                    ax.plot(x*factor,y,color=color,marker=marker,ms=4.4,ls=ls,lw=1.05,mec='white',
                            mew=.35,label=label)
                ax.tick_params(which='both',labelsize=8.8,top=True,right=True)
                ax.xaxis.set_major_locator(FixedLocator([.01,.02,.05,.1,.2,.5]))
                ax.xaxis.set_major_formatter(FixedFormatter(['0.01','0.02','0.05','0.1','0.2','0.5']))
                ax.yaxis.set_major_locator(MaxNLocator(5))
                ax.set_xlabel(r'Angular separation $\theta$ (deg)')
                ax.set_ylabel(r'$\Delta C_{\rm pos}$ (mas$^2$)')
            for ax in list(axes.flat)[len(panels):]:
                ax.remove()
            fig.legend(*axes.flat[0].get_legend_handles_labels(),loc='outside upper center',
                       frameon=False,ncol=2,fontsize=9)
            save(fig,output,stem)
    save_json(output/f'{stem}.json',manifest)
    return len(panels)


if __name__=='__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stage', choices=['dev','new','fresh','extra'], nargs='+', default=['fresh'])
    parser.add_argument('--root',type=Path,default=Path('results/summary'))
    parser.add_argument('--output',type=Path,default=Path('figures/v218'))
    opts = parser.parse_args()
    for stage in opts.stage:
        print(stage,plot(stage,opts.root,opts.output),'supported panels')
