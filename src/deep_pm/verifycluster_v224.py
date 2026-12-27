"""Independent terminal NGC checks from read-only J, prediction, and replay files."""
from pathlib import Path

import numpy as np
import pandas as pd

from .io import digest, read_summary


def _weights(f):
    # Reconstruct the masks without calling production sample or weight functions.
    bright = ~f.faint.to_numpy()
    on = f.on.to_numpy()
    w = np.zeros((2,len(f)))
    for i in range(8):
        sel = f.stratum.eq(i).to_numpy() & on
        b = sel & bright
        a = sel & ~bright
        common = min(b.sum(),a.sum())
        if common:
            w[0,b] = common/b.sum()
            w[1,a] = common/a.sum()
    q = np.where(on,1.,-.11789105027447147/.11441458639074605)
    h = np.stack([q*bright,q*~bright])
    return {k:z/z.sum(axis=1)[:,None] for k,z in [('matched1',w),('background1',h)]}


def verify(b,d):
    b,d = Path(b), Path(d)
    result = read_summary(d/'public/cluster.json')
    record = result['replay']
    p = d/'private_cluster_predictions.parquet'
    root = b/'v2.23'
    old = read_summary(root/'release.json')
    pred = read_summary(d/'public/predict.json')
    assert digest(p)==result['freeze']==pred['products']['cluster']['sha']
    assert digest(root/'release.json')==record['input']['receipt']
    for path in ['private_cluster_check.parquet','private_cluster_response.npy']:
        assert digest(root/path)==old['files']['v2.23/'+path]
    f = pd.read_parquet(root/'private_cluster_check.parquet')
    a = np.load(root/'private_cluster_response.npy',allow_pickle=False)
    z = pd.read_parquet(p).set_index('physical_id').loc[f.physical_id]
    assert len(f)==1609 and f.physical_id.is_unique and z.index.is_unique
    assert a.shape==(len(f),48,2)
    assert z['local'].sum()==pred['products']['cluster']['local']
    err = []
    for tag,subset in [('all',np.ones(len(f),bool)),('multi',f.primary_sample),('recommended',f.high_quality)]:
        sample = f[subset]
        for method,pair in _weights(sample).items():
            if method not in result['sets'][tag]:
                continue
            for key,w in zip(('bright','faint','diff'),[pair[0],pair[1],pair[1]-pair[0]]):
                test = result['sets'][tag][method][key]
                cm = (a[sample.index]*w[:,None,None]).sum(0)
                np.testing.assert_allclose(np.cov(cm,rowvar=False),test['synchronized_cov'],atol=1.e-13,rtol=0.)
                pm = sample[['pm_e','pm_n']].to_numpy()
                for model,delta in [('J',0.),('low',z[['low_e','low_n']].to_numpy()[subset]),
                                    ('local',z[['z_e','z_n']].to_numpy()[subset])]:
                    mu = ((pm-delta)*w[:,None]).sum(0)
                    err.append(abs(mu-test[model]['pm']).max())
    assert max(err)<1.e-10
    q = d/'private_cluster_visits.parquet'
    assert digest(q)==record['visits']
    assert digest(d/'private_cluster_remove.parquet')==record['remove']
    v = pd.read_parquet(q,columns=['physical_id','role','group','early','de','dn','detection_id','lever','weight'])
    assert v.detection_id.is_unique and v.weight.gt(0).all()
    h = v[v.role.eq('cluster')]
    assert set(f.physical_id)==set(h.physical_id)
    earlier = h[h.early].group.nunique()
    later = h[~h.early].group.nunique()
    assert [earlier,later]==result['group_counts']
    np.testing.assert_allclose(h.groupby('physical_id').lever.sum(),1.,rtol=0.,atol=1.e-12)
    mu = h.groupby('physical_id')[['de','dn']].first().loc[f.physical_id].to_numpy()
    replay = np.max(np.abs(mu-f[['pm_e','pm_n']].to_numpy()))
    assert replay<1.e-5
    out = dict(members=len(f),visits=len(h),groups=[int(earlier),int(later)],
                supported=int(z.supported.sum()),local=int(z.local.sum()),
                checked_pairs=len(err),max_pair_error=float(max(err)),max_replay_error=float(replay))


    extra=d/'public/cluster_controls.json'
    if not extra.is_file():
        return out
    check=read_summary(extra)
    assert check['base']==digest(d/'public/cluster.json')
    for name,sel in [('full',f),('ring',f[f.on]),('off',f[~f.on])]:
        used=h[h.physical_id.isin(sel.physical_id)]
        summary=check['ledger'][name]
        early=used.loc[used.early,'group']
        late=used.loc[~used.early,'group']
        assert (summary['run_cam'],summary['exp'],summary['visits'])==(early.nunique(),late.nunique(),len(used))
    p=d/'private_control_visits.parquet'
    assert check['visits']==digest(p)
    cv=pd.read_parquet(p)
    assert cv.detection_id.is_unique and not cv.detection_id.isin(h.detection_id).any()
    assert not cv.physical_id.isin(f.physical_id).any()
    stat=cv[cv.role.ne('test')]
    delta=np.max(abs(stat[['de','dn']].to_numpy()-stat[['je','jn']].to_numpy()))
    assert delta<1.e-5 and abs(delta-check['parity'])<1.e-10
    g=cv[cv.role.eq('test')]
    assert len(g)==0 or g.groupby('gid').physical_id.nunique().max()==1
    out.update(control_visits=len(cv),static_error=float(delta),gaia=int(g.physical_id.nunique()))
    return out
