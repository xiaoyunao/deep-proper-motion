"""v2.18 Gaia position controls. Use one visit or one distinct-exposure pair per star.

All position residuals and marginal errors are local E,N mas. The fit uses
neither target PMs nor a recentering. Only the dev estimates can set W/F/N.
"""
import numpy as np
import pandas as pd
from scipy.optimize import brentq

from .unified_model_v212 import clean


MEDIAN = .6744897501960817
NBOOT = 240
SEED = 218


def _select(f):
    """Stable hash order without inspecting residuals. Resolve one pair per eligible sid."""
    order = f[['sid','group','kind','night']].copy()
    order['site'] = f.kind.str.split('/').str[0]
    order['h'] = pd.util.hash_pandas_object(f[['sid','group']],index=False)
    # The catalogue normally has one visit per exposure. Respect remaining CCD ties.
    tie = next((k for k in ['detection_id','detector_id','observation_time'] if k in f),None)
    by = ['h','group']
    if tie:
        order[tie] = f[tie]
        by.append(tie)
    u = order.sort_values(by,kind='stable').drop_duplicates(['sid','group'])
    sd = u.kind.eq('APO/r')
    ns = u[~sd]

    def pair(a,keys):
        # Choose first hashed visit with a legal partner, then its first legal partner.
        within = a.groupby(keys,sort=False,observed=True)
        first = a[(within.cumcount()==0)&(within.sid.transform('size')>=2)].drop_duplicates('sid')
        partner = within.cumcount(ascending=True)==1
        second = a[partner].reset_index().set_index(keys)['index']
        return first.index.to_numpy(),second.reindex(pd.MultiIndex.from_frame(first[keys])).to_numpy(int)

    same = pair(ns,['sid','site','night'])
    other = pair(ns.drop_duplicates(['sid','site','night']),['sid','site'])
    return dict(sdss=(u[sd].drop_duplicates('sid').index.to_numpy(),),
                nsc=(ns.drop_duplicates('sid').index.to_numpy(),),
                same=same,other=other),len(order)-len(u)


def _evidence(f,ix):
    """Subtract common draws and source response vectors before computing pair variances."""
    def vectors(k,shape):
        a = np.stack(f[k].iloc[ix[0]]).reshape(len(ix[0]),*shape).astype(float)
        if len(ix)==2:a -= np.stack(f[k].iloc[ix[1]]).reshape(a.shape)
        return a
    def values(keys,i):
        return f[keys].iloc[i].to_numpy(float)
    i = ix[0]
    y = values(['x','y'],i)
    native = values(['raw_e','raw_n'],i)**2
    if len(ix)==2:
        j = ix[1]
        if not np.array_equal(f.sid.iloc[i].to_numpy(),f.sid.iloc[j].to_numpy()):
            raise ValueError('pair changed identity')
        y -= values(['x','y'],j)
        native += values(['raw_e','raw_n'],j)**2
    common = vectors('common',(48,2)).var(axis=1,ddof=1)
    source = (vectors('gradient',(2,7))**2).sum(axis=2)
    floorless = native+common+source
    if not (np.isfinite(y).all() and np.isfinite(floorless).all() and (floorless>0.).all()):
        raise ValueError('Invalid Gaia residual or variance component')
    return y,floorless,np.stack([native,common,source])


def _floor(y,v,k):
    """Exact pooled absolute median. Bracket by the middle two individual crossing radii."""
    a = np.abs(y).ravel()
    b = v.ravel()
    if not len(a):return np.nan
    j = len(a)//2
    split = ((a/MEDIAN)**2-b)/k
    lo,hi = np.sqrt(np.maximum(0.,np.partition(split,(j-1,j))[j-1:j+1]))
    if lo==hi:return float(lo)
    def score(x):
        return np.median(a/np.sqrt(b+k*x*x))-MEDIAN
    if score(lo)<=0:return float(lo)
    if score(hi)>=0:return float(hi)
    return float(brentq(score,lo,hi,xtol=1.e-7))


def _summary(y,v,k,w):
    std = np.sqrt(v+k*w*w)
    z = abs(y/std)
    return dict(floor=w,pooled_width=np.median(z)/MEDIAN,width=np.median(z,axis=0)/MEDIAN,
                c1=(z<=1.).mean(0),c95=(z<=1.95996398454).mean(0))


def _eta(total,independent):
    return np.sqrt(np.clip(total**2-independent**2,0.,total**2))


def _boot(y,v,k,labels,draws):
    # Each resample duplicates whole origins, with the same multiplicities in all arms.
    order = np.argsort(labels)
    return np.array([_floor(y[ix],v[ix],k) if len(ix) else np.nan
                     for weights in draws for ix in [np.repeat(order,weights[labels[order]])]])


def _ci(values):
    a = values[np.isfinite(values)]
    return dict(valid=len(a),ci95=np.percentile(a,[2.5,97.5]) if len(a) else None)


def train(df,fixed=None):
    """Estimate controls. On transfer, pass locked dev parameters to score F and N."""
    if 'sample' in df and not df['sample'].eq('test').all():raise ValueError('Gaia test only')
    if 'r' in df and not df.r.lt(21.).all():raise ValueError('bright training sample only')
    f = df[df.pointlike.eq(True).fillna(False)].reset_index(drop=True)
    if f[['sid','group','kind','origin','night']].isna().any().any():
        raise ValueError('Incomplete observing metadata')
    if f.groupby('sid').origin.nunique().gt(1).any():raise ValueError('multiple origins per source')
    selected,repeats = _select(f)
    labels,group = pd.factorize(f.origin,sort=True)
    draws = (np.random.default_rng(SEED).multinomial(len(group),np.full(len(group),1./len(group)),size=NBOOT)
             if len(group) else None)
    data,report,boot = {},{},{}
    for arm,ix in selected.items():
        idx = ix[0]
        k = len(ix)
        g = f.iloc[idx]
        item = report[arm] = dict(n=len(g),origins=g.origin.nunique(),groups=g.group.nunique(),
                                  nights=g.night.nunique(),sites={})
        if not len(g):
            item['estimate'] = None
            continue
        y,v,parts = _evidence(f,ix)
        data[arm] = y,v,k
        item.update(estimate=_floor(y,v,k),bias=np.median(y,axis=0),W=_summary(y,v,k,50.),
                    variance_medians=np.median(parts,axis=1))
        for site,pos in g.groupby(g.kind.str.split('/').str[0]).indices.items():
            item['sites'][site] = dict(n=len(pos),origins=g.origin.iloc[pos].nunique(),
                                       estimate=_floor(y[pos],v[pos],k))
        if item['origins']>=5:
            boot[arm] = _boot(y,v,k,labels[idx],draws)
            item['bootstrap'] = _ci(boot[arm])
    def enough(arm):
        return report[arm]['n']>=200 and report[arm]['origins']>=5
    values = {name:report[name]['estimate'] if enough(name) else 50. for name in ['sdss','nsc']}
    can_share = enough('nsc') and enough('same')
    values['eta'] = float(_eta(values['nsc'],report['same']['estimate'])) if can_share else 0.
    used = {key:float((fixed if fixed is not None else values)[key]) for key in values}
    if not 0<=used['eta']<=used['nsc'] or used['sdss']<0:raise ValueError('invalid F/N scales')
    for arm,(y,v,k) in data.items():
        s = used['sdss' if arm=='sdss' else 'nsc']
        u = np.sqrt(s*s-used['eta']**2) if arm=='same' else s
        report[arm].update(F=_summary(y,v,k,s),N=_summary(y,v,k,u))
    diagnostics = {}
    if can_share:
        diagnostics['eta'] = _ci(_eta(boot['nsc'],boot['same']))
        diagnostics['marginal_minus_same'] = _ci(boot['nsc']-boot['same'])
    if 'same' in boot and 'other' in boot:
        diagnostics['other_minus_same'] = _ci(boot['other']-boot['same'])
    # Avoid conflating a change in instrument mix with a same-night difference.
    common = np.intersect1d(f.sid.iloc[selected['same'][0]],f.sid.iloc[selected['other'][0]])
    by_sid = {}
    for arm in ('same','other'):
        pos = selected[arm][0]
        if not len(common):break
        loc = pd.Index(f.sid.iloc[pos]).get_indexer(common)
        y,v,k = data[arm]
        by_sid[arm] = _floor(y[loc],v[loc],k)
    return clean(dict(**values,used=used,transfer=fixed is not None,input_visits=len(df),
        point_visits=len(f),stars=f.sid.nunique(),duplicates=repeats,diagnostics=report,
        supported={a:enough(a) for a in selected},shared_supported=can_share,
        bootstrap=diagnostics,seed=SEED,draws=NBOOT,unit='mas',variance_order=['native','common','gradient'],
        same_stars=dict(n=len(common),**by_sid)))
