"""Paired faint-star residuals on the existing signed tracks. No calibration.

HLC and GPS1+ entries are catalogue minus external, already subtracted by
the track fitter. The held galaxies have no matched faint-r selection.
The conditional statistics compare populations within common sky blocks.
"""
import numpy as np
import pandas as pd
from scipy.stats import t as student

from . import stellar_metrics_v216 as metrics
from .unified_model_v212 import clean

MODES='JT'
EXTERNAL=('HLC','GPS1+')
BINS={'20':(20,21),'21':(21,22),'22':(22,23),'23':(23,23.5),
      '22a':(22,22.5),'22b':(22.5,23)}
GROUPS=('origin','early','late')
MIN_CELL=3
COLUMNS=[m+a for m in MODES for a in 'en']


def _raw(g,boot=True):
    """v2.16 uncentred levels and synchronized catalogue differences."""
    z=metrics.compact(g,MODES,['JT'],np.array([[0,1]]),boot=boot)
    return {k:v for k,v in z.items() if k not in ('conditional','order','bounds','power')}


def _sensitivity(g,external):
    # The same rows enter J and T, independent of measured residuals.
    point=g.pointlike.eq(True).fillna(False)
    s=g[['Jse','Jsn']].to_numpy(float)
    valid=(np.isfinite(s)&(s>0)).all(1)
    high=s.max(1)>10.
    masks=dict(pointlike=point,other_shape=g.pointlike.eq(False).fillna(False),
               high_J=valid&high,low_J=valid&~high)
    if external:
        s=g[['error_e','error_n']].to_numpy(float)
        valid=(np.isfinite(s)&(s>=0)).all(1)
        high=s.max(1)>5.
        masks.update(high_external=valid&high,low_external=valid&~high)
    return {k:_raw(g[mask],False) for k,mask in masks.items()}


def _cells(g):
    """One median and its leave-one-group versions in each eligible origin."""
    cells={}
    for origin,a in g.groupby('origin',sort=False):
        if len(a)<MIN_CELL:continue
        y=a[COLUMNS].to_numpy(float).reshape(-1,2,2)
        r=dict(n=len(a),value=np.median(y,axis=0),origin={origin:None})
        for key in GROUPS[1:]:
            codes,ids=pd.factorize(a[key])
            r[key]={v:(np.median(y[codes!=i],axis=0) if len(ids)>1 else None)
                    for i,v in enumerate(ids)}
        cells[origin]=r
    return cells


def _contrast(*arms):
    """Equal-origin mean of paired block medians; arms A−B or (A−B)−(C−D).

    Membership and eligible blocks are fixed before deletion. A run/night
    deletion recomputes all affected cell medians in every arm. An origin
    with no surviving row in any required cell cannot contribute that draw.
    """
    keys=sorted(set.intersection(*(set(a) for a in arms)))
    out=dict(blocks=len(keys),n=[sum(a[k]['n'] for k in keys) for a in arms])
    if min(out['n'])<10:return out
    sign=np.array([1,-1] if len(arms)==2 else [1,-1,-1,1])
    def subtract(v):
        return np.einsum('i,ijk->jk',sign,np.asarray(v))
    base={k:subtract([a[k]['value'] for a in arms]) for k in keys}
    total=np.stack(list(base.values())).sum(0)
    avg=total/len(keys)
    out.update(value=avg,delta=avg[1]-avg[0])
    for name in GROUPS:
        touched={}
        for k in keys:
            for h in set().union(*(a[k][name] for a in arms)):
                touched.setdefault(h,[]).append(k)
        status=out[name]=dict(groups=len(touched))
        if len(touched)<5:continue
        estimates=[]
        counts=[]
        for h,affected in touched.items():
            val=total.copy()
            n=len(keys)
            for k in affected:
                z=[a[k][name].get(h,a[k]['value']) for a in arms]
                val-=base[k]
                if any(v is None for v in z):
                    n-=1
                else:
                    val+=subtract(z)
            counts.append(n)
            if n:estimates.append(val/n)
        status.update(min_blocks=min(counts),valid=len(estimates))
        if min(counts)==0 or len(keys)<5:continue
        def ci(x,draws):
            n=len(draws)
            half=student.ppf(.975,n-1)*np.sqrt(n-1)*draws.std(axis=0)
            return np.stack((x-half,x+half))
        b=np.stack(estimates)
        status.update(ci=ci(avg,b).transpose(1,0,2),
                      delta_ci=ci(out['delta'],b[:,1]-b[:,0]))
    return out


def _external_mag(g):
    def category(x):
        a=x.to_numpy(float,na_value=np.nan)
        return np.where(np.isfinite(a),np.searchsorted([20,21,22,23,23.5],a,side='right'),6)
    ref=g['refmag'] if 'refmag' in g else pd.Series(np.nan,index=g.index)
    k=category(ref)
    mix=np.bincount(category(g.r)*7+k,minlength=49).reshape(7,7)
    return dict(finite=np.count_nonzero(k!=6),migration=mix,
                both={b:_raw(g[ref.between(lo,hi,inclusive='left')&g.r.between(lo,hi,inclusive='left')])
                      for b,(lo,hi) in BINS.items()},
                raw={b:_raw(g[ref.between(lo,hi,inclusive='left')])
                     for b,(lo,hi) in BINS.items()})


def run(df,stage):
    """Return public aggregates only. The caller excludes any training overlaps."""
    select=df['sample'].isin((*EXTERNAL,'QSO','held'))
    f=df[select]
    for k in ('physical_id','sid'):
        if k in f and (not f[k].is_unique or f[k].isna().any()):raise ValueError(k)
    if 'strict' in f and not f.strict.fillna(False).all():raise ValueError('Partial track')
    held=f['sample'].eq('held')
    frame=f[f.joint & ((held & f.span.ge(1)) |
                       (~held & f.zone.eq(3) & f['mode'].eq('joint_multi_epoch')))]
    if frame[list(GROUPS)].isna().any().any():raise ValueError('Missing group')
    if not np.isfinite(frame[COLUMNS].to_numpy(float)).all():raise ValueError('Unpaired motion')
    h=frame[frame['sample'].eq('held')]
    data=dict(stage=stage,modes=MODES,groups=GROUPS,bins=BINS,min_cell=MIN_CELL,
              levels=metrics.NAMES,changes=metrics.STATS,seed=metrics.SEED,nrep=metrics.NREP,
              held_all=_raw(h),samples={},support={},external_mag={},
              migration_bins=['<20','20','21','22','23','>=23.5','missing'],
              thresholds=dict(J_max_axis=10.,external_max_axis=5.,tail=20.))
    galaxies=_cells(h)
    for label in ('QSO',*EXTERNAL):
        g=frame[frame['sample'].eq(label)]
        data['support'][label]=dict(input=f['sample'].eq(label).sum(),primary=len(g),
                        finite_r=np.isfinite(g.r).sum(),bins=g.r.between(20,23.5,inclusive='left').sum())
        if not len(g):continue
        if label in EXTERNAL:data['external_mag'][label]=_external_mag(g)
        bins={key:g[g.r.between(lo,hi,inclusive='left')] for key,(lo,hi) in BINS.items()}
        blocks={key:_cells(t) for key,t in bins.items()}
        if label=='QSO':qso=blocks
        rows=data['samples'][label]={}
        for key,t in bins.items():
            a=blocks[key]
            cond=dict(vs_held_all=_contrast(a,galaxies))
            if key!='20':cond['vs_20']=_contrast(a,blocks['20'])
            if label in EXTERNAL and 'QSO' in data['samples']:
                cond['vs_QSO']=_contrast(a,qso[key])
                if key!='20':
                    cond['vs_20_minus_QSO']=_contrast(a,blocks['20'],qso[key],qso['20'])
            rows[key]=dict(raw=_raw(t),contrasts=cond,sensitivity=_sensitivity(t,label in EXTERNAL))
    return clean(data)
