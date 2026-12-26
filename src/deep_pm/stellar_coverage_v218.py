"""Conditional coverage of fixed T motions and leave-run/night positions.

The caller supplies matched residuals and complete W covariance, including
external terms when needed. This module never fits a source or a coefficient.
"""
import numpy as np
import pandas as pd

from .unified_model_v212 import clean

BINS = {'20': (20,21), '21': (21,22), '22': (22,23), '22a': (22,22.5),
        '22b': (22.5,23), '23': (23,23.5)}
GROUPS = ('origin','early','late')
MODES = 'WFN'
PAIRS = ('WF','WN','FN')
SAMPLES = ('test','QSO','held','HLC','GPS1+')
TASKS = ('pm','sdss','nsc')
SEED = 218
NREP = 240


def _scores(f, point, floor):
    """Propagate only the eligible perturbations. Invalid states cannot alter support."""
    w = np.stack(f.W).astype(float).reshape(-1,4)
    c = np.repeat(w[:,None],3,axis=1)
    if point.any():
        def response(name):
            return np.stack(f.loc[point,name]).astype(float).reshape(-1,4)
        c[point,1] += ((floor['sdss']**2-2500)*response('Gsd')
                       + (floor['nsc']**2-2500)*response('Gns'))
        c[point,2] = c[point,1]
        if floor['eta']:
            c[point,2] += floor['eta']**2*response('Goff')
    if not np.isfinite(c).all() or not np.allclose(c[:,:,1],c[:,:,2],atol=1e-7,rtol=1e-7):
        raise ValueError('Invalid astrometric covariance')
    ve, vn = c[:,:,0], c[:,:,3]
    cross = (c[:,:,1]+c[:,:,2])/2
    det = ve*vn - cross**2
    if np.any(ve<=0) or np.any(det<=0):
        raise ValueError('Non-positive covariance, check input propagation')
    r = f[['Te','Tn']].to_numpy(float)
    if not np.isfinite(r).all():
        raise ValueError('Incomplete residual for a matched target')
    sigma = np.sqrt(c[:,:,[0,3]])
    z = r[:,None,:]/sigma
    u, v = r[:,0,None], r[:,1,None]
    chi2 = (vn*u*u + ve*v*v - 2*cross*u*v)/det
    hits = np.stack([abs(z)<=1,abs(z)<=1.95996398454],axis=2)
    return r, sigma, z, chi2, hits


def _summaries(p, modes):
    """Last three dimensions of p are model, coverage level and axis."""
    c1, c95 = p[...,0,:], p[...,1,:]
    dev = abs(c1-.6827)
    levels = np.stack((c1,c95,dev),axis=-2)
    out = {m:levels[...,j,:,:] for j,m in enumerate(modes)}
    for pair in PAIRS:
        if pair[1] in modes:
            out[pair] = out[pair[1]]-out[pair[0]]
    return out


def _named(k, x):
    prefix = 'd' if len(k)>1 else ''
    return {prefix+name:x[...,j,:] for j,name in enumerate(('c1','c95','dev1'))}


def _intervals(hits, keys, modes):
    """Resample equal-probability groups. All arms and axes share every draw."""
    labels, ids = pd.factorize(keys)
    n = len(ids)
    if n<5:
        return None
    weights = np.random.default_rng(SEED).multinomial(n,np.full(n,1/n),NREP)
    totals = np.stack([np.bincount(labels,weights=axis,minlength=n)
                       for axis in hits.reshape(len(hits),-1).T],axis=1)
    numer = np.einsum('ij,jk->ik',weights,totals)
    denom = weights @ np.bincount(labels,minlength=n)
    p = (numer/denom[:,None]).reshape(NREP,len(modes),2,2)
    draws = _summaries(p,modes)
    ci = np.percentile(np.stack(list(draws.values()),axis=1),[2.5,97.5],axis=0)
    return {key:_named(key,ci[:,j]) for j,key in enumerate(draws)}


def _cell(f, idx, arrays, point, intervals):
    g = f.iloc[idx]
    n = len(idx)
    keys = (*GROUPS,'test_group') if 'test_group' in g and g.test_group.notna().all() else GROUPS
    groups = {k:g[k].nunique() for k in keys}
    k = int(point[idx].sum())
    out = dict(n=n,pointlike=k,groups=groups)
    if n<10:
        return out
    modes = MODES if k else 'W'
    r, sigma, z, chi2, hits = arrays
    h = hits[idx,:len(modes)]
    summaries = _summaries(h.mean(0),modes)
    out.update(bias=np.median(r[idx],axis=0),nruns=np.median(g.nruns),
               nnights=np.median(g.nnights),repeat=int(g['repeat'].sum()))
    for j,m in enumerate(modes):
        a = abs(z[idx,j])
        out[m] = dict(**_named(m,summaries[m]),sigma=np.median(sigma[idx,j],axis=0),
                      tail3=(a>3).mean(0),p68z=np.percentile(a,68,axis=0),
                      ellipse95=np.mean(chi2[idx,j] <= -2*np.log(.05)))
    if k:
        out['paired'] = {pair:_named(pair,summaries[pair]) for pair in PAIRS}
    if intervals:
        for key in keys:
            q = _intervals(h,g[key],modes)
            if q is not None:
                out['ci_'+key] = q
    return out


def _detail(f, floor):
    f = f.reset_index(drop=True)
    point = (f.pointlike.eq(True).fillna(False)&f['sample'].ne('held')).to_numpy(bool)
    arrays = _scores(f,point,floor)
    r = f.r.to_numpy(float,na_value=np.nan)
    bins = {'all':np.ones(len(f),bool),'bright':np.isfinite(r)&(r<21)}
    bins.update({key:(r>=lo)&(r<hi) for key,(lo,hi) in BINS.items()})
    single = f.nruns.eq(1).to_numpy(bool)
    multi = f.nruns.gt(1).to_numpy(bool)
    repeated = f['repeat'].to_numpy(bool)
    out = {}
    for sample in (*SAMPLES,'pooled'):
        mask = point if sample=='pooled' else f['sample'].eq(sample).to_numpy(bool)
        if not mask.any():
            continue
        rows = out[sample] = {}
        if sample=='test':
            keys = ('all','bright')
        elif sample=='held':
            keys = ('all',)
        else:
            keys = ('all',*BINS)
        for key in keys:
            base = mask & bins[key]
            if not base.any():
                continue
            primary = key not in ('22a','22b')
            subsets = dict(all=base)
            if sample=='pooled' and primary:
                subsets.update(single_run=base&single,multi_run=base&multi,
                               repeat=base&repeated,no_repeat=base&~repeated)
            elif sample not in ('pooled','held') and primary:
                subsets.update(point=base&point,other=base&~point)
            for part,q in subsets.items():
                if not q.any():
                    continue
                intervals = ((sample=='QSO' and key in ('20','21','22','23') and part!='other')
                             or (sample=='test' and key=='bright' and part!='other')
                             or (sample=='held')
                             or (sample=='pooled' and primary and (part=='all' or key=='all')))
                rows.setdefault(key,{})[part] = _cell(f,np.flatnonzero(q),arrays,point,intervals)
    return out


def run(df, coeff):
    floor = {k:float(coeff[k]) for k in ('sdss','nsc','eta')}
    if (not all(np.isfinite(v) and v>=0 for v in floor.values())
            or floor['eta']>floor['nsc']+1e-7):
        raise ValueError('Invalid fixed noise parameters')
    if not df['task'].isin(TASKS).all() or not df['sample'].isin(SAMPLES).all():
        raise ValueError('Unknown sample or task')
    external = df.task.eq('pm') & df['sample'].isin(['HLC','GPS1+'])
    f = df[~external]
    if 'sid' in f and (f.sid.isna().any() or f.duplicated(['task','sid']).any()):
        raise ValueError('Duplicate or missing sid within task')
    if 'physical_id' in f:
        # Prediction rows carry sid; physical_id may be provided only on the PM rows.
        identified = f[f.physical_id.notna()]
        if identified.duplicated(['task','physical_id']).any():
            raise ValueError('Duplicate physical_id within task')
    if f[[*GROUPS,'nruns','nnights','repeat']].isna().any().any():
        raise ValueError('Missing observation group or time support')
    out = dict(floors_mas=floor, seed=SEED, nrep=NREP, bins=BINS, groups=GROUPS,
               excluded_external_pm=int(external.sum()),tasks={},
               units={'pm':'mas/yr','sdss':'mas','nsc':'mas'},
               prediction_group='test_group is actual withheld run or night if supplied',
               rows='one per source and task; all includes W on ineligible shapes; pooled eligible points only',
               eligibility='pointlike and not held; other shapes and held galaxies W only',
               coverage='fractions E/N, 1 and 1.959964 sigma; ellipse95 uses full 2D chi-square',
               widths='median marginal sigma; p68z is P68 absolute normalized residual; tail3 exceeds 3 sigma',
               contrasts='right minus left, dev1=abs(c1-0.6827); group bootstrap CIs [lower,upper] x [E,N]',
               limitations='Intervals conditional on origin / early / late separately; below 5 groups or 10 '
               'records no CI. No external catalogue PM evaluation. Positional predictions conditional on membership.')
    for task,g in f.groupby('task',observed=True):
        out['tasks'][task] = _detail(g,floor)
    return clean(out)
