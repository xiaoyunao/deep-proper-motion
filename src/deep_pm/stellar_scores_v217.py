"""Paired J/L/T comparisons on one signed, complete-trajectory cohort.

Run separately for each input cache. The caller supplies truth-subtracted
residuals and propagated per-axis errors (HLC/GPS1+ errors separate).
No target pruning or zero-point recentering is done here.
"""
import numpy as np
from . import stellar_metrics_v216 as metrics, stellar_spatial_v216 as spatial
from .unified_model_v212 import clean

MODES='JLT'


def _quality(df):
    for key in ('sid','physical_id'):
        if key in df and (df[key].isna().any() or not df[key].is_unique):
            raise ValueError('Duplicate or missing '+key)
    if 'strict' in df and not df.strict.fillna(False).all():
        raise ValueError('Restrict to explicit whole-trajectory support before scoring')
    if df['sample'].isna().any() or df['sample'].eq('cluster').any():
        raise ValueError('Missing sample or cluster member in the general scorecard')
    if df.joint.isna().any() or df.indep.isna().any():
        raise ValueError('Missing joint or independence label')
    pm=df[[m+a for m in MODES for a in 'en']].to_numpy(float)
    if not np.isfinite(pm).all():
        raise ValueError('Incomplete paired residuals')
    # Invalid errors cannot silently remove a source from point statistics.
    coverage={}
    for label,g in df.groupby('sample'):
        if not len(g):continue
        _,sigma=metrics.arrays(g,MODES)
        good=(np.isfinite(sigma)&(sigma>0)).all(2)
        coverage[label]=dict(n=len(g),both_axes=good.sum(0),common=good.all(1).sum())
    return coverage


def _density(q):
    data=metrics.frame_density(q,MODES)
    for b in data.get('trend',[]):
        rows=q[q.r.between(b['r']-.125,b['r']+.125,inclusive='left')]
        if len(rows)!=b['n']:raise ValueError('Trend bin support changed')
        vals,_=metrics.arrays(rows,MODES)
        b['p68']=np.percentile(np.linalg.norm(vals,axis=2),68,axis=0)
    return data


def run(df,stage):
    coverage=_quality(df)
    held=df['sample'].eq('held')
    common=df.joint & ((held & df.span.ge(1)) |
                       (~held & df.zone.eq(3) & df['mode'].str.startswith('joint',na=False)))
    frame=df[common]
    if frame[['origin','early','late']].isna().any().any():
        raise ValueError('Missing paired deletion-group identity')
    scores=metrics.run(df,MODES,stage,pair_names=('JL','JT','LT'))
    scores['coverage_input']=clean(coverage)
    for label,g in df.groupby('sample'):
        counts=scores['metrics'][label+'_0']
        key='multi' if label=='held' else 'joint'
        if counts[key]['n']!=frame['sample'].eq(label).sum():
            raise ValueError('Joint membership mismatch in '+label)
        if label=='held':continue
        if counts['joint']['n']!=counts['multi']['n']+counts['dual']['n']:
            raise ValueError('Unrecognized joint mode in '+label)
        if label in ('QSO','HLC','GPS1+'):
            q=frame[frame['sample'].eq(label)&frame['mode'].eq('joint_multi_epoch')]
            scores['density'][label]=clean(_density(q.sort_values('sid')))
    # The scalar contrast uses raw pair sums before leave-region/scan/night jackknifing.
    sky=spatial.run(frame,MODES,stage,comparison='L',midpoint=(0,1,2))
    for label,q in sky['fields'].items():
        if label+'_0' in scores['metrics'] and label not in ('HLC','GPS1+'):
            if q['n']!=scores['metrics'][label+'_0']['multi']['n']:
                raise ValueError('Spatial denominator mismatch in '+label)
    return scores,sky
