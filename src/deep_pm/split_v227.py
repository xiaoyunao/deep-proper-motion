"""Signed T regression and repeat covariance for paired W0 fits only.

Old PMs, input variance for fitting, and held prediction rows are read-only.
The v226 split table stores ve,vn,en with W0. Here ae,an,aen use repeat.
"""
import hashlib
from multiprocessing import get_context
import numpy as np
import pandas as pd
from .motion_v226 import factor, sandwich
from .metrics_v226 import quant, med, cov2, norm


def _noise(solution):
    _, h, w = solution
    used = np.any(h != 0, axis=(0, 2))
    if not np.all(np.isfinite(w[used]) & (w[used] > 0)):
        raise ValueError('Invalid IRLS weight for an active column')
    x = np.zeros_like(h, dtype=float)
    x[:, used] = h[:, used] / np.sqrt(w[used])[None, :, None]
    return x


def difference_cov(a, b, repeat, n, p):
    """Aligned detection columns, including zeros for absent rows."""
    ref, phot = factor(a[1]-b[1], n, p)
    assert len(ref) == 48
    return sandwich(_noise(a)-_noise(b), repeat) + ref.T@ref/47 + phot@phot.T


def direct_cov(a, b, repeat, n, p):
    """Independent check: stack the two 2D estimates, then difference."""
    f = np.concatenate([_noise(a), _noise(b)])
    h = np.concatenate([a[1], b[1]])
    ref = np.einsum('pna,nda->pd', h, n)
    phot = np.einsum('pna,naj->pj', h, p)
    joint = np.cov(ref) + phot@phot.T + (f.transpose(1,0,2)@repeat@f.transpose(1,2,0)).sum(0)
    d = np.c_[np.eye(2), -np.eye(2)]
    return d@joint@d.T


def _audit_split(v, ground, influence, hist, split):
    """Obtain actual H, w for each half. Check PM parity and archived order."""
    from . import replay_v226 as r
    if split.empty:
        return split.assign(ae=np.nan, an=np.nan, aen=np.nan, joint_delta=np.nan)
    center, _, inputs, *_ = r.panels(v, hist)
    assert np.array_equal(influence.detection_id, v.detection_id)
    starts = np.r_[np.flatnonzero(~v.physical_id.duplicated()), len(v)]
    early = v.kind.eq('APO/r').to_numpy()
    unit = v.night.astype(str).to_numpy(copy=True)
    unit[early] = [s.rsplit(':',1)[0] for s in v.group[early].astype(str)]
    work = set(split.physical_id)
    H = influence[['h2','h3','h6','h7']].to_numpy().reshape(-1,2,2)
    w = influence.weight.to_numpy()
    ce = r.calibrate(inputs[2], inputs[3], v.kind.to_numpy(), r.ERROR)
    rows = []
    ground = ground.set_index('physical_id')
    for i, j in zip(starts[:-1], starts[1:]):
        pid = v.physical_id.iat[i]
        if pid not in work:
            continue
        s = slice(i,j)
        args = tuple(x[s] for x in inputs)
        _, t, _, _, n, p = args
        e, u = early[s], unit[s]
        half, (runs, nights) = r.pattern(e, u, t, pid)

        def emit(name, a, b, label=''):
            q = difference_cov(a,b,ce[s],n,p)
            joint = direct_cov(a,b,ce[s],n,p)
            np.testing.assert_allclose(q,joint,atol=1e-6,rtol=1e-7)
            rows.append((pid,name,label,*list(a[0]-b[0]),q[0,0],q[1,1],q[0,1],abs(q-joint).max()))
        if len(runs)>1 and len(nights)>1:
            assert not set(u[half]) & set(u[~half])
            emit('both', r.partial(args,center,half), r.partial(args,center,~half))
        if len(nights)>1:
            emit('late', r.partial(args,center,e|half), r.partial(args,center,e|~half))
        if len(runs)>1:
            full = (ground.loc[pid,['E','N']].to_numpy(float),H[s].transpose(1,0,2),w[s])
            for scan in runs:
                mask = u==scan
                if (~mask).sum()>=2 and np.ptp(t[~mask])>0:
                    emit('single',r.partial(args,center,mask|~e),full,scan)
    z = pd.DataFrame(rows,columns='physical_id method unit de dn ae an aen joint_delta'.split())
    for k in ('physical_id','method','unit'):
        np.testing.assert_array_equal(z[k].values,split[k].values)
    np.testing.assert_allclose(z[['de','dn']],split[['de','dn']],atol=1e-6,rtol=1e-7)
    return pd.concat([split,z[['ae','an','aen','joint_delta']]],axis=1)


def _worker(task):
    from . import replay_v226 as r
    ix, hist, _ = task
    g, h, a, b = r.solve(task)
    a = _audit_split(r.F.iloc[ix].reset_index(drop=True),g,h,hist,a)
    return g,h,a,b


def sample(v, law, workers=1, hist=False):
    """QA only, after prod.CTX and replay_v226.CACHE are bound. Visits in original source order."""
    from . import replay_v226 as r
    v = v.reset_index(drop=True)
    if not len(v) or not v.detection_id.is_unique or v.physical_id.nunique()!=v.physical_id.ne(v.physical_id.shift()).sum():
        raise ValueError('Empty, repeated or interleaved input')
    keys = ['F','WEIGHT','ERROR']
    old = {key:getattr(r,key) for key in keys if hasattr(r,key)}
    r.F, r.WEIGHT, r.ERROR = v, {}, law
    seq = []
    try:
        by = ['component',v.split.eq('outside')] if hist else ['component']
        for key, block in v.groupby(by,sort=False):
            if hist:
                k, outside = key
                r.old.grid.LOOKUP.clear()
                r.old.grid.D = r.B/('v2.19' if outside else 'v2.17')
                r.old.grid.prepare_lookup(k)
            starts = np.flatnonzero(~block.physical_id.duplicated())
            cuts = np.r_[starts[np.r_[True,np.diff((starts//1100+np.arange(len(starts))//40))>0]],len(block)]
            tasks = [(block.index[i:j].to_numpy(),hist,'none' if hist else 'all') for i,j in zip(cuts[:-1],cuts[1:])]
            if workers>1:
                with get_context('fork').Pool(min(len(tasks),workers)) as pool:
                    seq.extend(pool.imap(_worker,tasks))
            else:
                seq.extend(map(_worker,tasks))
            if hist:
                r.old.grid.LOOKUP.clear()
    finally:
        for key in keys:
            if key in old:
                setattr(r,key,old[key])
            else:
                delattr(r,key)
    return tuple(pd.concat(z,ignore_index=True) for z in zip(*seq))


def _stats(q, weighted):
    x = q[['de','dn']].to_numpy(float)
    weights = q['inv_pi'].to_numpy(float)
    if weighted:
        weights = weights / q.groupby('physical_id').physical_id.transform('size').to_numpy()
    def rate(x):
        return np.average(x,axis=0,weights=weights)
    length = norm(x)
    out = dict(n=len(q),sources=q.physical_id.nunique(),p68=quant(length,weights,.68),
               p95=quant(length,weights,.95),median=med(x,weights),
               n_eff=weights.sum()**2/(weights@weights))
    old = cov2(q.ve,q.vn,q.en) if 'method' in q else cov2(q.pe+q.ve,q.pn+q.vn,q.pen)
    new = cov2(q.ae,q.an,q.aen)
    out['changed'] = int((abs(new-old).max((1,2))>1e-8).sum())
    for name, cov in [('W0',old), ('repeat',new)]:
        good = np.isfinite(cov).all((1,2)) & (cov[:,0,0]>0) & (np.linalg.det(cov)>0)
        if not good.any():
            out[name] = dict(n=0)
            continue
        w = weights[good]
        def avg(x):
            return np.average(x,axis=0,weights=w)
        z = x[good]/np.sqrt(np.diagonal(cov[good],axis1=1,axis2=2))
        d = np.einsum('ni,nij,nj->n',x[good],np.linalg.inv(cov[good]),x[good])
        out[name] = dict(n=good.sum(),z=med(z,w),pull=1.4826*med(abs(z-med(z,w)),w),
                         one=avg(abs(z)<=1),two=avg(abs(z)<=2),axis3=avg(abs(z)>3),
                         ellipse=[avg(d<=-2*np.log(v)) for v in (.32,.05)],five=avg(d>25))
    if 'method' in q and q.method.eq('single').all():
        a = q[['a','b']].to_numpy()
        out.update(single=quant(norm(a),weights,.68),full=quant(norm(a-x),weights,.68))
    return out


def report(g, splits, held, targets):
    """targets: physical_id,kind_target,half,inv_pi. Never balance by fitted motion."""
    meta = targets[['physical_id','kind_target','half','inv_pi']].merge(g[['physical_id','runs']],validate='one_to_one',on='physical_id')
    assert len(meta)==len(targets)
    meta['scans'] = np.where(meta.runs.eq(1),'one','many')
    out = {}
    for df,label in ((splits,'method'),(held,'side')):
        if not len(df):
            continue
        group = df.merge(meta,on='physical_id',validate='many_to_one')
        if label=='side':
            group['side']=group.side.map({0:'SDSS',1:'NSC'})
        for (kind,half,scans,method), z in group.groupby(['kind_target','half','scans',label]):
            assert not (scans=='one' and method in ('both','single','SDSS'))
            if z.physical_id.nunique()>=5:
                out[f'{kind}/{half}/{scans}/{method}'] = dict(source=_stats(z,True),row=_stats(z,False))
    return out


def _compare(old, new, pk, integers, real, arrays=''):
    """Reorder sources, never visits or repeated held measurements within a source."""
    a = old.sort_values(pk,kind='stable').reset_index(drop=True)
    b = new.sort_values(pk,kind='stable').reset_index(drop=True)
    assert len(a)==len(b)
    if len(a)==0:
        return {'rows':0}
    for name in [pk]+integers.split():
        np.testing.assert_array_equal(a[name].to_numpy(),b[name].to_numpy())
    result = {'rows':len(a)}
    for name in real.split()+arrays.split():
        x,y = [np.stack(t[name]).astype(float) for t in (a,b)]
        loose = name=='response'
        np.testing.assert_allclose(x,y,atol=1.e-5 if loose else 1.e-6,rtol=1.e-5 if loose else 1.e-7,equal_nan=True)
        result[name] = float(np.max(np.abs(x[np.isfinite(x)]-y[np.isfinite(x)]),initial=0.))
    return result


def _select(f):
    f = f.copy()
    f['kind_target'] = np.select([f.stage.eq('stars'),f.stage.eq('test')],['star','qso'],default='other')
    f['multi'] = f.sdss_runs.gt(1)
    f['rank227'] = [hashlib.sha256(('227/'+str(i)).encode()).hexdigest() for i in f.physical_id]
    f = f.sort_values('rank227')
    pool = f[f.pointlike & f.kind_target.ne('other')].copy()
    keys = ['kind_target','half','multi']
    z = pool.groupby(keys)
    pool['inv_pi'] = np.maximum(z.physical_id.transform('size')/64,1.)
    panel = z.head(64).copy()
    support = pd.concat([f[f.key_id.lt(0) | f.status.ne('processed')],
                         f.nlargest(2,'nfit'),f[(f.ra_deg<1)|(f.ra_deg>359)].head(4),f[f.obs_gi.isna()].head(2),
                         f.groupby(['component','pointlike','stage']).head(2)])
    counts = [[*k,len(q),min(64,len(q))] for k,q in z]
    return pd.concat([panel,support]).drop_duplicates('physical_id'), panel, counts


def _panel_history(f, i):
    x = f[['physical_id','split','use']].drop_duplicates('physical_id').copy()
    x['rank227'] = [hashlib.sha256(('227/'+str(v)).encode()).hexdigest() for v in x.physical_id]
    ids = x.sort_values('rank227').groupby(['split','use']).head(8)
    return set(ids.physical_id) | set(i.loc[i.status.ne('processed'),'physical_id'])


def main():
    from . import replay_v226 as r
    from .catalogue_v226 import Research
    assert (r.B/'v2.12/production/delta').is_dir()
    r.base()
    cat = Research(r.D/'solution.json')
    signed = 'cca228c0408d53e097485d593c2ee6d818885c34006c223dc2dd29083f0a0c24'
    assert r.digest(r.D/'solution.json')==signed
    error = r.read_summary(cat.bound('public/error.json'))
    law = error['law']
    assert law==r.read_summary(r.P/'weight.json')['law'] and error['W']=='W0' and error['E']=='repeat'
    assert law.get('APO/r',[1,50])==[1,50]
    roster = pd.read_parquet(cat.bound('final_roles.parquet'))
    result = dict(solution=signed,seed=227,parts={},law=law,thresholds=dict(double=[1e-6,1e-7],response=[1e-5,1e-5]))
    selected, ground, diffs, holds = [],[],[],[]
    for part, spec in cat.meta['files'].items():
        hist = part=='history'
        idx = cat.index[cat.index.part==part]
        path = cat.bound(spec['panel'])
        if hist:
            ids = _panel_history(pd.read_parquet(path,columns=['physical_id','split','use']),idx)
            counts = []
        else:
            f = roster.merge(idx[['physical_id','nfit','status']],on='physical_id',validate='one_to_one')
            assert len(f)==len(idx)
            chosen, s, counts = _select(f)
            selected.append(s)
            ids = set(chosen.physical_id)
        v = pd.read_parquet(path,filters=[('physical_id','in',list(ids))])
        assert set(v.physical_id)==ids and len(v)==idx[idx.physical_id.isin(ids)].nfit.sum()
        # Reverse the source blocks only, preserving every member in its signed order.
        v = v.assign(order227=v.physical_id.map({j:i for i,j in enumerate(reversed(v.physical_id.unique()))}))
        v = v.sort_values('order227',kind='stable').drop(columns='order227')
        g, h, a, b = sample(v,law,max(1,r.N-2),hist)
        assert set(g.physical_id)==ids and len(g)==len(ids)
        assert h.detection_id.is_unique and set(h.detection_id)==set(v.detection_id)
        p = result['parts'][part] = dict(strata=counts,rows=len(g),visits=len(v),longest=g.nfit.max(),
                 one=g.runs.eq(1).sum(),multi=g.runs.gt(1).sum(),missing_colour=v.loc[v.obs_gi.isna(),'physical_id'].nunique(),
                 roles=idx[idx.physical_id.isin(ids)].groupby(['role','status','pointlike']).size().to_dict(),
                 amended=idx[idx.physical_id.isin(ids)].revised.eq(True).sum(),
                 at_wrap=((v.ra_deg<1)|(v.ra_deg>359)).sum(),law_counts=v.kind.fillna('absent').value_counts().to_dict(),
                 joint_delta=a.joint_delta.max(),diff_rows=int((abs(a.ve-a.ae)>1e-8).sum()))
        def ref(key):
            if key=='influence':
                frame = pd.read_parquet(cat.bound(spec[key]))
                return frame[frame.detection_id.isin(v.detection_id)]
            return pd.read_parquet(cat.bound(spec[key]),filters=[('physical_id','in',list(ids))])
        p['ground'] = _compare(ref('ground'),g,'physical_id','early nfit runs nights active_s active_n dom',
                  'jE jN ra dec E N xe xn baseline lever neff','cov parts response photo external')
        p['influence'] = _compare(ref('influence'),h,'detection_id','','weight e n de neff largest se sn h0 h1 h2 h3 h4 h5 h6 h7')
        p['splits'] = _compare(ref('splits'),a,'physical_id','method unit','de dn a b span1 span2 ve vn en')
        p['held'] = _compare(ref('held'),b,'physical_id','side unit group count','de dn pe pn pen ve vn ae an aen')
        if not hist:
            ground.append(g[['physical_id','runs']])
            diffs.append(a)
            holds.append(b)
        r.trace('split audit',part,len(g),len(a),p['joint_delta'])
    result['summary'] = report(*[pd.concat(rows,ignore_index=True) for rows in (ground,diffs,holds,selected)])
    result['passed'] = True
    r.save_json(r.B/'v2.27/public/split_cov.json',r.clean(result))

if __name__=='__main__':
    main()
