"""P2. Signed group means, great-circle correlation and NGC 5466. No refits.

All indices, members and group labels remain in memory. Only summary statistics
leave run() and cluster(). J is the first mode and T the last.
"""
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy.stats import t as student

from . import stellar_spatial_v216 as sp, stellar_cluster_v216 as ngc
from .unified_model_v212 import clean

SEED = 219
GROUPS = sp.GROUPS
REFSPAN = 13.785184634202093
REFCOV = np.array([[.005**2, .17*.005*.004], [.17*.005*.004, .004**2]])
CHI = -2*np.log([1-.6827, .05])


def _subsets(f):
    h = f[f['sample'].eq('held') & f.span.ge(1)]
    q = f[f['sample'].eq('QSO') & f['mode'].eq('joint_multi_epoch')
          & f.r.between(21., 23., inclusive='left')]
    return q.sort_values('sid'), h.sort_values('sid')


def _support(g, modes):
    info = dict(n=len(g), groups=[g[k].nunique() for k in GROUPS])
    if not len(g):
        return info
    y = g[[m+c for m in modes for c in 'en']].to_numpy(float).reshape(len(g), len(modes), 2)
    info.update(mean=y.mean(0), median=np.median(y, axis=0))
    if 'edge' not in g or not g.edge.notna().all():
        return info
    sel = g.edge.lt(.05).to_numpy()
    n = int(sel.sum())
    info['edge_n'] = n
    if min(n, len(g)-n) >= 5:
        info['edge_minus_inner'] = np.median(y[sel], 0)-np.median(y[~sel], 0)
        dt = y[:, -1]-y[:, 0]
        info['edge_delta_minus_inner_delta'] = np.median(dt[sel], 0)-np.median(dt[~sel], 0)
    return info


def _angular(x, y, auto, modes, seed):
    """All primary pairs. Outside half a degree, sample to cap memory and CPU.

    Express the second vector in the first endpoint EN basis by parallel
    transport. For auto pairs also keep the signed EN,NE terms in sid order.
    """
    k = len(modes)
    by, ids = {}, {}
    for name in GROUPS:
        z, keys = pd.factorize(pd.concat([x['f'][name], y['f'][name]], ignore_index=True))
        if (z < 0).any():
            raise ValueError('missing group')
        ids[name] = (z[:len(x['f'])], z[len(x['f']):])
        by[name] = np.zeros((len(keys), sp.N, 1+k))
    rng = np.random.default_rng(seed)
    total = np.zeros((sp.N, 1+k))
    sums = np.zeros((sp.N, k*8))
    seen = [np.zeros(len(a['f']), bool) for a in (x, y)]
    nt = x['tree'].count_neighbors(y['tree'], sp.CHORD[-1])
    if auto:
        nt = (nt-len(x['u']))//2
    rate = min(1., 1_500_000 / max(nt, 1))
    chunks = sp.pairchunks(x, y, auto, rng, np.inf)
    possible = 0
    for i, j, b, nall, _ in chunks:
        possible += nall
        if rate < 1:
            keep = (b < 4) | (rng.random(len(b)) < rate)
            i, j, b = i[keep], j[keep], b[keep]
        if not len(b):
            continue
        main = (b >= 1) & (b < 4)
        seen[0][i[main]] = True
        seen[1][j[main]] = True
        e, n, h, m = sp.transport(x['a'][i], x['d'][i], y['a'][j], y['d'][j])
        east, north = (e*h+n*m)[:,None], (n*h-e*m)[:,None]
        for ix, key in enumerate(('y','z')):
            r, t = np.moveaxis(y[key][j], -1, 0)
            a, c = np.moveaxis(x[key][i], -1, 0)
            u, v = east*r-north*t, north*r+east*t
            if ix == 0:
                raw = np.c_[np.ones(len(b)), a*u+c*v]
            sums[:, ix*4*k:(ix+1)*4*k] += sp.grouped_sum(np.c_[a*u, a*v, c*u, c*v], b, sp.N)
        total += sp.grouped_sum(raw, b, sp.N)
        for name, (ii, jj) in ids.items():
            l, r = ii[i], jj[j]
            diff = l != r
            z = by[name]
            z += sp.grouped_sum(raw, l*sp.N+b, len(z)*sp.N).reshape(z.shape)
            z += sp.grouped_sum(raw[diff], r[diff]*sp.N+b[diff], len(z)*sp.N).reshape(z.shape)
    table = sp.sum_primary(total)
    matrix = sp.div(sp.sum_primary(sums), table[:,[0]]).reshape(-1, 2, 4, k)
    dot = matrix[:,:,0]+matrix[:,:,3]
    np.testing.assert_allclose(dot[:,0], sp.div(table[:,1:], table[:,[0]]), atol=1e-8)
    stats = sp.main_blocks(total, by, midpoint=(0,1,2) if modes == 'JLT' else None)
    for key, v in by.items():
        used = sp.sum_primary(v)[:,-1]
        full = table[-1]
        loo = sp.div(full[1:]-used[:,1:], full[0]-used[:,[0]])
        if full[0] and np.isfinite(loo).all():
            stats[key]['max_abs_influence'] = abs(loo-dot[-1,0]).max(axis=0)
            stats[key]['max_pair_fraction'] = (used[:,0]/full[0]).max()
    return dict(possible=possible, rate_outside=rate, n=table[:,0].astype(int),
                objects=[len(x['u']),len(y['u'])],
                objects_main=[(seen[0]|seen[1]).sum()] if auto else [a.sum() for a in seen],
                raw=dot[:,0], centered=dot[:,1], matrix=matrix, errors=stats)


def _jackknife(central, loo):
    if len(loo) < 5 or not np.isfinite(loo).all():
        return None
    width = np.std(loo,axis=0)*np.sqrt(len(loo)-1)*student.ppf(.975,len(loo)-1)
    return np.stack([central-width, central+width], -1)


def _field_jackknife(motion, metadata):
    """Drop the entire mean/contrast if any contributing member is touched."""
    out = {}
    square = (motion**2).sum(2)
    center = np.sqrt(square.mean(0))
    for key in GROUPS:
        touched = defaultdict(set)
        for row, meta in enumerate(metadata):
            for group in meta[key]:
                touched[group].add(row)
        counts = np.array([len(v) for v in touched.values()])
        record = dict(groups=len(touched), effective=counts.sum()**2/(counts@counts),
                      max_fraction=counts.max()/len(motion))
        if counts.max() < len(motion):
            pred = np.array([np.sqrt(np.maximum(0., (square.sum(0)-square[list(v)].sum(0))
                                     / (len(motion)-len(v)))) for v in touched.values()])
            record.update(ci=_jackknife(center,pred),
                          delta=_jackknife(center-center[0],pred-pred[:,[0]]),
                          influence=abs(pred-center).max(0))
        out[key] = record
    return out


def _coverage(y, cov):
    good = np.isfinite(cov).all(axis=(2,3))
    if not good.all() or np.min(np.linalg.eigvalsh(cov)) <= 0:
        return dict(invalid=int((~good).sum()), non_positive=True)
    factor = np.sqrt(np.diagonal(cov, axis1=2, axis2=3))
    mark = abs(y)/factor
    z2 = np.einsum('nmi,nmij,nmj->nm', y, np.linalg.inv(cov), y)
    return dict(n=len(y), axis68=(mark<=1).mean(0),axis95=(mark<=1.959964).mean(0),
                ellipse68=(z2<=CHI[0]).mean(0),ellipse95=(z2<=CHI[1]).mean(0))


def _field_summary(rows, meta, dev=None, cv=True):
    y = np.array([z[0] for z in rows])
    # Number of intersecting sky footprints and connected sets. Sky overlap
    # need not imply shared membership because each origin owns its input.
    centers = np.array([r['center'] for r in meta])
    radius = meta[0]['cover']
    close = np.linalg.norm(centers[:,None]-centers[None,:],axis=2) < 2*np.sin(np.deg2rad(radius))
    from scipy.sparse.csgraph import connected_components
    groups = connected_components(close, directed=False, return_labels=False)
    rms = np.sqrt(np.mean((y*y).sum(2),axis=0))
    data = dict(fields=len(rows), objects=sum(o['size'] for o in meta),
                overlap_upper_pairs=int(np.triu(close,1).sum()), sky_sets_lower=groups,
                rms=rms, velocity_kms=4.74047*np.array([20.,50.])[:,None]*rms,
                mean=y.mean(0), mean_abs=abs(y).mean(0), scatter=y.std(0,ddof=1),
                errors=_field_jackknife(y,meta))
    if rows[0][1] is None:
        return data
    ind = np.stack([x[1] for x in rows])
    draw = np.stack([x[2] for x in rows])
    common = np.einsum('nmki,nmkj->nmij',draw, draw)/47
    cov = ind+common
    trace = lambda a: np.sqrt(np.trace(a,axis1=-2,axis2=-1).mean(0))
    # Use identical draw indices across all fields. This quantifies the
    # simulation noise in the common term only.
    rng = np.random.default_rng(SEED)
    cnt = rng.multinomial(48, np.full(48,1/48), size=500)
    first = np.einsum('nmdi,nmdi->dm',draw,draw)
    means = np.einsum('bd,nmdi->bnmi', cnt, draw, optimize=True)
    var = (cnt@first-(means**2).sum((1,3))/48)/47/len(rows)
    excess = np.einsum('nmi,nmj->nmij', y, y)-cov
    data.update(conditional=trace(cov), independent=trace(ind), common=trace(common),
                covariance=cov.mean(0), extra_moment=excess.mean(0),
                common_mc95=np.percentile(np.sqrt(np.maximum(0,var)),[2.5,97.5],axis=0),
                conditional_coverage=_coverage(y,cov))
    if len(excess) >= 5:
        estimate = np.trace(excess,axis1=2,axis2=3)
        loo = (estimate.sum(0)-estimate)/(len(estimate)-1.)
        data['extra_trace_origin95'] = _jackknife(estimate.mean(0),loo)
    if dev and dev['fields'] >= 5 and 'extra_moment' in dev:
        train = np.asarray(dev['extra_moment'])
        if y.shape[1] == 2:
            train = train[[0,-1]]
        eig, axes = np.linalg.eigh(train)
        extra = (axes*np.maximum(0,eig)[:,None,:])@axes.transpose(0,2,1)
        data['dev_calibrated'] = _coverage(y, cov+extra)
        data['dev_n'] = dev['fields']
    if not cv:
        return data
    # Hold out the sky support and both representative observation groups.
    # No distribution shifts applied to the estimate of PM itself.
    supported, pred, train_counts = [], [], []
    for i, a in enumerate(meta):
        use = [j for j,b in enumerate(meta) if not close[i,j] and
               all(a[k].isdisjoint(b[k]) for k in GROUPS)]
        if len(use)<5:
            continue
        v, mat = np.linalg.eigh(excess[use].mean(0))
        extra = (mat*np.maximum(0,v)[:,None,:])@mat.transpose(0,2,1)
        pred.append(cov[i]+extra)
        supported.append(i)
        train_counts.append(len(use))
    data['cv_fields'] = len(supported)
    if supported:
        data.update(cv_base=_coverage(y[supported],cov[supported]),
                    cv_plus=_coverage(y[supported],np.stack(pred)), train_range=[min(train_counts),max(train_counts)])
    return data


def _measure(g, modes, indices, weights, basis=None):
    seq = []
    for m in modes:
        t = g.iloc[indices]
        if {m+'draw',m+'cov'}.issubset(g):
            y, v, d = ngc._arrays(t,m)
        else:
            y = t[[m+'e',m+'n']].to_numpy(float)
            v = d = None
        if basis is not None:
            R = basis[indices]
            y = np.einsum('nij,nj->ni',R,y)
            if d is not None:
                d = d@R.transpose(0,2,1)
                v = R@v@R.transpose(0,2,1)
        seq.append((weights@y, np.einsum('n,nij->ij',weights**2,v) if v is not None else None,
                    np.einsum('n,ndi->di',weights,d) if d is not None else None))
    return tuple(None if any(z is None for z in a) else np.stack(a) for a in zip(*seq))


def _geometry(g, center):
    """Equal-area azimuthal coordinates, east/north, same center for all shapes."""
    x,y,z = center
    a, d = np.arctan2(y,x),np.arctan2(z,np.hypot(x,y))
    u = ngc.unit(g.ra,g.dec)
    xy = np.stack([u@[-np.sin(a), np.cos(a),0], u@[-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)]],1)
    norm = np.sqrt(2/(1+u@center))
    xy = np.rad2deg(xy*norm[:,None])
    # Parallel transport to the EN basis at the center. Identity at zero separation.
    aa,dd = np.deg2rad(g[['ra','dec']].to_numpy(float)).T
    R = np.tile(np.eye(2),(len(g),1,1))
    ok = np.linalg.norm(u-center,axis=1)>1e-11
    e,n,h,k = sp.transport(aa[ok],dd[ok],a,d)
    c,s = e*h+n*k,n*h-e*k
    R[ok] = np.stack([c,s,-s,c],1).reshape(-1,2,2)
    return xy, R


def _apertures(g, modes, dev, cv, historical=False):
    """One field per origin. All shapes use the same randomized priority."""
    records, fields = defaultdict(list), defaultdict(list)
    counts = [5,10,20,40]
    if historical:
        counts = [10]
    for idx,(_,t) in enumerate(g.groupby('origin')):
        u = ngc.unit(t.ra,t.dec)
        center = np.median(u, axis=0)
        if np.linalg.norm(center)<1.e-8:
            continue
        center /= np.linalg.norm(center)
        xy, rot = _geometry(t,center)
        order = np.random.default_rng(SEED).permutation(len(t))
        for radius in ((.21,) if historical else (.145,.21)):
            rad = np.rad2deg(2*np.sin(np.deg2rad(radius)/2))
            x, y = xy.T
            circle = np.linalg.norm(u-center,axis=1) < np.deg2rad(rad)
            half = rad*np.sqrt(np.pi)/4
            strip = (abs(x)<4*half) & (abs(y)<half)
            arrangements = {'circle':circle}
            if not historical:
                arrangements.update(strip=strip,difference=strip,split=circle)
            for name, mask in arrangements.items():
                if historical:
                    seq = np.flatnonzero(mask)
                    sel = seq[np.random.default_rng(216).permutation(len(seq))]
                else:
                    sel = order[mask[order]]
                for n in counts:
                    if name=='difference':
                        near,far = sel[x[sel]<0],sel[x[sel]>=0]
                        if min(len(near),len(far))<n:
                            continue
                        ii = np.r_[near[:n],far[:n]]
                        w = np.repeat([-1.,1.],n)/n
                    elif name=='split':
                        if len(sel)<2*n:
                            continue
                        ii = sel[:2*n]
                        w = np.repeat([-1.,1.],n)/n/np.sqrt(2.)
                    else:
                        if len(sel)<n:
                            continue
                        ii = sel[:n]
                        w = np.full(n,1/n)
                    key = f'{name}_{radius:.3f}_{n}'
                    records[key].append(_measure(t,modes,ii,w,None if historical else rot))
                    groups = {k:set(t[k].iloc[ii]) for k in GROUPS}
                    bound = radius if name in ('circle','split') else np.rad2deg(
                        2*np.arcsin(np.deg2rad(half*np.sqrt(17))/2))
                    fields[key].append(dict(field=idx,center=center,size=len(ii),cover=bound,**groups))
    out = {key:_field_summary(v,fields[key],dev.get(key),cv)
           for key,v in records.items() if len(v)>=3}
    if historical:
        return out
    comparisons = {}
    # Fixed common sky cohorts, independent of outcomes. Contrasts are
    # paired in fields, not independently pooled field estimates.
    for n in counts:
        for first,second in [
            (f'circle_0.145_{n}',f'circle_0.210_{n}'),
            (f'circle_0.145_{n}',f'strip_0.145_{n}'),
            (f'circle_0.210_{n}',f'strip_0.210_{n}'),
            (f'circle_0.210_5',f'circle_0.210_{n}')]:
            if first == second:
                continue
            if first not in out or second not in out:
                continue
            a,b = [{m['field']: (r[0],m) for r,m in zip(records[key],fields[key])}
                   for key in (first,second)]
            common = sorted(a.keys() & b.keys())
            motion,meta = [],[]
            for j in common:
                motion.append(np.stack([a[j][0],b[j][0]],1))
                meta.append({key:a[j][1][key]|b[j][1][key] for key in GROUPS})
            if len(meta)<3:
                continue
            motion = np.array(motion)
            changes = {}
            for k,m in enumerate(modes):
                v = _field_jackknife(motion[:,k],meta)
                changes[m] = {key: row['delta'][1] if row.get('delta') is not None else None
                              for key,row in v.items()}
            comparisons[first+'-'+second] = dict(fields=len(meta),
                rms=np.sqrt(np.mean((motion**2).sum(-1),axis=0)),change_ci=changes)
    out['fixed_fields'] = comparisons
    return out


def _replay_fresh():
    from .stellar_inventory_v213 import B
    from .io import read_summary,digest
    p = B/'v2.17/private_fresh_fit.parquet'
    if digest(p)!=read_summary(B/'v2.17/fresh_fit.json')['sha']:
        raise ValueError('v217 fresh signature')
    z = pd.read_parquet(p,columns=['sid','sample','r','ra','dec','zone','mode','joint','span',
                                  *GROUPS,*[m+k for m in 'JLT' for k in 'en']], use_threads=False)
    q,h = _subsets(z[z.joint & (z.zone.eq(3)|z['sample'].eq('held'))])
    # Keep the original v2.17 seeded subsampling in the replay only.
    a,b = sp.prepare(q,'JLT'),sp.prepare(h,'JLT')
    replay = {}
    for idx, (label,y) in enumerate([('QQ',a),('Qgal',b)]):
        result = sp.pairs(a,y,idx==0,216+idx,gindex=1,comparison='L',midpoint=(0,1,2))
        replay[label] = dict(objects=[len(q),len(y['f'])], raw=result['raw'][-1],
                             centered=result['centered'][-1], n=result['n'][-1], rate=result['probability'])
    return replay


def run(stage,f,dev=None):
    """f is the parent's frozen joint trajectory sample after pilot removal."""
    if not f.sid.is_unique or not f.physical_id.is_unique:
        raise ValueError('unresolved identity')
    modes = 'JLT' if ('Le' in f and f.Le.notna().all()) else 'JT'
    q,h = _subsets(f)
    out = dict(stage=stage,modes=modes,edges=sp.EDGES,groups=GROUPS,seed=SEED,
               scale_deg=[.05,.5],span=[REFSPAN-4,REFSPAN+4],components={},apertures={})
    if stage=='fresh':
        out['replay_v217'] = _replay_fresh()
    for tag, s in [('QSO',q),('held',h)]:
        out['components'][tag] = {c:_support(s[s.component.eq(c)],modes) for c in range(4)}
    def compare(a,b):
        x = sp.prepare(a,modes) if len(a)>1 else None
        y = sp.prepare(b,modes) if len(b) else None
        result = {}
        if x is not None:
            result['QQ'] = _angular(x,x,True,modes,SEED)
            if y is not None:
                result['Qgal'] = _angular(x,y,False,modes,SEED+1)
        return result
    out['pairs'] = compare(q,h)
    out['removed'] = {}
    if 'collision' in f:
        if f.collision.isna().any():
            raise ValueError('missing collision flag')
        out['removed'] = dict(QSO=q.collision.sum(),held=h.collision.sum())
        q,h = q[~q.collision], h[~h.collision]
        if sum(out['removed'].values()):
            out['clean_pairs'] = compare(q,h)
        else:
            out['clean_pairs'] = 'identical_input'
    q,h = [s[abs(s.span-REFSPAN)<=4] for s in (q,h)]
    for tag, s in [('Q21',q[q.r<22]),('Q22',q[q.r>=22]),('held',h)]:
        train = (dev or {}).get('apertures',{}).get(tag,{})
        out['apertures'][tag] = _apertures(s,modes,train,stage=='dev')
    return clean(out)


def _cluster_sample(g, method, ratio=ngc.RATIO):
    t = g if method=='background' else g[g.on]
    faint = t.faint.to_numpy(bool)
    w = np.ones(len(t))
    if method=='matched':
        cell = t.groupby(['stratum','faint']).size().unstack(fill_value=0)
        w = (t.stratum.map(cell.min(axis=1)).to_numpy()/
             t.groupby(['stratum','faint']).stratum.transform('size').to_numpy())
    if method=='background':
        if min((~t.on & t.faint.eq(v)).sum() for v in (True, False))<5:
            return None
        w[~t.on.to_numpy()] = -ratio
    b,a = w*(~faint), w*faint
    if min(b.sum(),a.sum())<5:
        return None
    return t,b/b.sum(),a/a.sum()


def _cluster_moments(g,method,ratio=ngc.RATIO,compact=False):
    selected = _cluster_sample(g,method,ratio)
    if selected is None:
        return {}
    t,b,a = selected
    out = dict(n=len(t), neff=[1/(b@b),1/(a@a)])
    arrays = {m:ngc._arrays(t,m) for m in 'JLT'}
    y = np.stack([arrays[m][0] for m in 'JLT'],axis=1)
    for key,w in [('bright',b),('faint',a),('delta',a-b)]:
        v = np.einsum('n,nki->ki',w,y)
        ref = np.zeros(2) if key=='delta' else ngc.REF
        d = v-ref
        r = np.linalg.norm(d,axis=1)
        sub = out[key] = dict(mean=v,residual=d,norm=r,delta=r-r[0],shift=v-v[0])
        if compact:
            continue
        sub['moments'] = {}
        for m in 'JLT':
            moment = ngc.moment(arrays[m],w)
            if key!='delta':
                cov = moment['cov']
                # r in [-1,+1] couples the Cholesky-whitened errors of
                # the reference and mean. No inferred Gaia covariance.
                cross = np.linalg.cholesky(cov)@np.linalg.cholesky(REFCOV).T
                moment['difference_cov'] = np.stack([cov+REFCOV-rho*(cross+cross.T) for rho in (-1,0,1)])
            sub['moments'][m] = moment
    if compact:
        return out
    # Match the historical v216/v217 stratum bootstrap. The external PM
    # fluctuation is common across both groups and every candidate method.
    for key in ('sid',*GROUPS,'stratum'):
        if method=='background' and key=='stratum':
            continue
        i,names = pd.factorize(t[key].astype(str))
        n = len(names)
        res = dict(groups=n)
        if n>=5:
            draws = np.random.default_rng(5466216).multinomial(n,np.full(n,1./n),size=1000)
            samples = []
            for w in (b,a):
                counts = draws@np.bincount(i,weights=w,minlength=n)
                sums = np.zeros((n,3,2))
                np.add.at(sums,i,w[:,None,None]*y)
                samples.append(np.einsum('ij,jkm->ikm',draws,sums)/np.where(
                    counts>0,counts,np.nan)[:,None,None])
            ok = np.isfinite(np.stack(samples)).all((0,2,3))
            res['valid'] = ok.sum()
            if ok.sum()>=950:
                refs = np.random.default_rng(SEED).multivariate_normal(ngc.REF,REFCOV,size=ok.sum())
                for tag,arr in zip(('bright','faint','delta'), [*samples,samples[1]-samples[0]]):
                    z = arr[ok] if tag=='delta' else arr[ok]-refs[:,None,:]
                    norm = np.linalg.norm(z,axis=-1)
                    res[tag] = dict(residual_ci=np.percentile(z,[2.5,97.5],axis=0),
                                    norm_ci=np.percentile(norm,[2.5,97.5],axis=0),
                                    change_ci=np.percentile(norm-norm[:,[0]],[2.5,97.5],axis=0))
        out[key] = res
    return out


def cluster():
    """Exact v217 order for the originally disclosed QSO and CMD controls."""
    from .stellar_inventory_v213 import B, BASE
    from .io import digest, read_summary
    source = B/'v2.17/private_new_fit.parquet'
    meta = B/'v2.16/new/private_cluster.parquet'
    sha = digest(source)
    if sha!=read_summary(B/'v2.17/new_fit.json')['sha'] or digest(B/'v2.12/release.json')!=BASE:
        raise ValueError('cluster fit baseline')
    f = pd.read_parquet(source,use_threads=False)
    members = pd.read_parquet(meta,use_threads=False)
    s = f[f.strict & f['mode'].astype('string').str.startswith('joint',na=False) &
          f.joint & f.zone.eq(3)]
    t = s[s.physical_id.isin(members.physical_id)]
    t = t.drop(columns=list((set(t.columns)&set(members.columns))-{'physical_id'})).merge(
        members,on='physical_id',validate='1:1')
    span = float(t.span.median())
    q = s[s['sample'].eq('QSO') & (abs(s.span-span)<=4)]
    out = dict(modes='JLT',fit_sha=sha,member_sha=digest(meta),external=ngc.REF,external_cov=REFCOV,
               n=len(t),span=span,cmd=[len(members),len(t)],legacy={})
    for mag in [21,22]:
        g = q[q.r.between(mag,mag+1,inclusive='left')]
        out['legacy'][mag] = _apertures(g,'JLT',{},False,True)
    for k in ('raw','matched','background'):
        out[k] = _cluster_moments(t,k)
    out['flow'] = [[int((t.on.eq(v)&t.faint.eq(h)).sum()) for h in (False,True)] for v in (True,False)]
    out['sensitivity'] = {str(l):_cluster_moments(t,'background',l*ngc.RATIO,True) for l in (.5,1.5)}
    return clean(out)
