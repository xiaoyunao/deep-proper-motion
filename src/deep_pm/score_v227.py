"""Independent T quality readout. No coordinate or motion corrections here.

All group statistics are evaluated *after* signing. The roles file is a left
lookup, never a population cut. Only coarse aggregates leave the allocation.
"""
import hashlib
import json
import os
from pathlib import Path
import numpy as np
import pandas as pd
from .metrics_v226 import stat, norm, quant, med, cov2


def _public(x):
    if isinstance(x, dict):
        return {str(k): _public(v) for k, v in x.items()}
    if isinstance(x, np.ndarray):
        return _public(x.tolist())
    if isinstance(x, (tuple, list)):
        return [_public(y) for y in x]
    if isinstance(x, (float, np.floating)):
        return round(float(x), 9) if np.isfinite(x) else None
    if isinstance(x, (np.bool_, np.integer)):
        return x.item()
    return x


def _sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for s in iter(lambda: f.read(2**20), b''):
            h.update(s)
    return h.hexdigest()


def _bind(df, root):
    """v224 physical identities already collapse aliases. v225 and v226 mark exposure to T."""
    import duckdb
    root = Path(root)
    r, p, u = (root/f'v2.{v}' for v in (24, 25, 26))
    assert _sha(u/'solution.json') == 'cca228c0408d53e097485d593c2ee6d818885c34006c223dc2dd29083f0a0c24'
    ix = json.loads((u/'solution.json').read_text())
    sig = dict(role=json.loads((r/'public/roles.json').read_text())['hashes'][1],
               seen25=json.loads((p/'public/prepare.json').read_text())['sha'],
               seen26=ix['sha'][ix['index']])
    assert sig['role']=='e76e174201b36f8a3484e23a85134a5ca2eeb6787463a1cbb2cb973081053531'
    assert sig['seen25']=='af5d70e6dbc63d0e66b61362d4ac394454d75bd218ebf69f06d8176befbf5085'
    files = dict(role=r/'private_roles.parquet', seen25=p/'roles.parquet', seen26=u/ix['index'])
    ids = df[['physical_id']].reset_index(drop=True)
    ids['idx'] = np.arange(len(ids))
    with duckdb.connect() as db:
        db.execute("set memory_limit='8GB';set threads=3;set preserve_insertion_order=false;set max_temp_directory_size='1GiB'")
        if os.getenv('TMPDIR'):
            db.execute('set temp_directory=?', [os.environ['TMPDIR']])
        db.register('wanted', ids)
        for name, path in files.items():
            if _sha(path) != sig[name]:
                raise ValueError('old role fingerprint mismatch: ' + name)
            db.read_parquet(str(path)).create_view('by_'+name)
        a = db.sql("""select w.idx,v.role,v.spec,v.reserve,v.trained,v.confirmed,
                y.physical_id is not null as seen25,z.physical_id is not null as seen26
           from wanted w left join by_role v using (physical_id)
            left join by_seen25 y using (physical_id)
            left join by_seen26 z using (physical_id)""").df()
        assert a.idx.is_unique
    a = a.set_index('idx').reindex(ids.index)
    a.role = a.role.fillna('other')
    for col in ['spec', 'reserve', 'trained', 'confirmed', 'seen25', 'seen26']:
        a[col] = a[col].fillna(False).astype(bool)
    assert df.held.fillna(False).sum() == (df.held.fillna(False).to_numpy() & a.role.ne('other')).sum()
    return a, sig


def _rms(x):
    return np.sqrt(np.mean(np.sum(x*x, axis=-1)))


def _eff(w):
    w = np.asarray(w, float)
    return w.sum()**2 / (w@w) if w.sum() else 0.


def _strength(keys):
    c = pd.Series(keys).value_counts(dropna=False).values
    return dict(n=len(c), eff=_eff(c), peak=c.max()/c.sum() if len(c) else None)


def _cell_pair(a, b, seed, nboot, infer=True):
    """Table = ring32, J E/N, T E/N, n, ring8. Each cell votes once."""
    a, b = (np.asarray(x, float).reshape(-1, 7) for x in (a,b))
    cells, i, j = np.intersect1d(a[:,0], b[:,0], return_indices=True)
    n = len(cells)
    if n == 0:
        return dict(cells=0)
    assert np.all(a[i,6] == b[j,6])
    blocks, code, counts = np.unique(a[i,6], return_inverse=True, return_counts=True)
    out = dict(cells=n, blocks=len(blocks), effective=_eff(counts),
               members=[int(a[i,5].sum()), int(b[j,5].sum())])
    # A single set of block multiplicities is shared by both methods and magnitude bins.
    can = infer and _eff(counts) >= 5
    k = len(blocks)
    bag = np.random.default_rng(seed).multinomial(k, np.full(k, 1./k), nboot) if can else None
    z = []
    for key, col in [('J',1),('T',3)]:
        x,y = a[i,col:col+2],b[j,col:col+2]
        raw = np.c_[x, y, (x*y).sum(1), (x*x).sum(1), (y*y).sum(1)]
        sums = np.zeros((k,7))
        np.add.at(sums, code, raw)

        def measure(m):
            x0,y0 = m[:,:2],m[:,2:4]
            cov = m[:,4] - (x0*y0).sum(1)
            var = (m[:,5] - (x0*x0).sum(1)) * (m[:,6] - (y0*y0).sum(1))
            good = var > 1.e-18
            cor = np.full(len(m), np.nan)
            cor[good] = cov[good]/np.sqrt(var[good])
            return np.c_[cor, y0-x0]
        v = measure(raw.mean(0, keepdims=True))[0]
        d = out[key] = dict(rho=v[0] if n>1 else None, dark_minus_bright=v[1:])
        if can:
            t = measure((bag@sums)/(bag@counts)[:,None])
            ok = np.isfinite(t).all(1)
            if ok.sum() >= .95*nboot:
                d['rho_delta_ci'] = np.quantile(t[ok], [.025,.975], axis=0)
            d['boot_n'] = ok.sum()
            z.append(t[:,0])
    if can:
        dc = z[1]-z[0]
        if np.isfinite(dc).sum() >= .95*nboot:
            out['rho_T_minus_J_ci'] = np.nanquantile(dc, [.025,.975])
    return out


def historical(base='results/summary'):
    """Historical comparisons only. Purely public data, no new truth labels."""
    d = Path(base)
    sky = json.loads((d/'v226_spatial.json').read_text())['summary']
    old = json.loads((d/'v226_test.json').read_text())
    out = dict(seed=226, boot=5000, panels={}, fixed={}, half={})
    for tag, n, refs in [('test',599,[.513,.111,.174]), ('control',642,[.472,.117,.188])]:
        v = _cell_pair(sky[tag+'/21']['values'], sky[tag+'/22']['values'], 226, 5000)
        assert v['cells']==n
        np.testing.assert_allclose([v['J']['rho'],v['T']['rho'],v['T']['dark_minus_bright'][1]],
                                   refs, atol=.00055, rtol=0)
        out['panels'][tag] = v
        if tag=='test':
            aa,bb = [np.asarray(sky[tag+'/'+m]['values']) for m in ('21','22')]
            _,i,j=np.intersect1d(aa[:,0],bb[:,0],return_indices=True)
            out['common_t']=np.c_[aa[i,3:5],bb[j,3:5]]
    for m in ('21','22'):
        key = 'test/'+m
        g = {k: old['summary'][key+'/'+k] for k in ('point','recommended','single','multi')}
        p,s,l = (g[k] for k in ('point','single','multi'))
        assert p['n'] == s['n'] + l['n']
        assert p['T']['count20'] == s['T']['count20'] + l['T']['count20']
        a = np.asarray(sky[key]['values'])
        vals = [_rms(a[:,1:3]), _rms(a[:,3:5])]
        np.testing.assert_allclose([p['n'],p['J']['p68'],p['T']['p68'],*vals,*p['T']['median'],
                                    s['T']['p68'],s['T']['count20'],p['T']['count20']],
            ([35640,6.578,5.620,2.487,1.544,-.102,-.106,6.750,355,381] if m=='21' else
             [18511,10.178,9.455,3.437,2.659,-.203,.117,11.187,984,1067]), atol=.0006,rtol=0)
        out['fixed'][m] = dict(rms=vals, single_share_of_tail=s['T']['count20']/p['T']['count20'],
            zero_ci=old['interval'][m]['simultaneous'], slopes=p['slopes'],
            **{k:dict(J=u['J'],T=u['T']) for k,u in g.items()})
    out['half']={str(h):old['summary'][f'test/half{h}/point']['T'] for h in (21.,21.5,22.,22.5)}
    return _public(out)

def _matrix(a, which='T'):
    keys = ['E','N'] if which=='T' else ['pm_e','pm_n']
    return a[keys].to_numpy(dtype=float)


def _stats(a):
    """No per-object release. Keep low-count denominators, censor cells with <5."""
    item = dict(n=len(a), blocks=a.coarse.nunique(), origins=a.origin.nunique(),
                missing=a.obs_gi.isna().sum())
    if len(a)<5:
        return item
    x, j = _matrix(a), _matrix(a,'J')
    r = norm(x)
    C = cov2(*a[['ve','vn','en']].to_numpy(dtype=float).T)
    assert np.isfinite(C).all() and (C[:,0,0]>0).all() and (np.linalg.det(C)>0).all()
    e = np.sqrt(np.diagonal(C,axis1=1,axis2=2))
    item.update(J=stat(j), T=stat(x,C), over20_single=((r>20)&a.sdss_runs.eq(1)).sum(),
        tail_in=int(((r>20)&(norm(j)<=20)).sum()), tail_out=int(((r<=20)&(norm(j)>20)).sum()),
        axis_over5=(np.abs(x)>5*e).mean(0))
    return item


def _maps(a):
    work = a.groupby('cell')
    medians = work[['pm_e','pm_n','E','N']].median()
    medians['size'] = work.size()
    medians['block'] = work.coarse.first()
    assert not work.coarse.nunique().gt(1).any()
    tab = medians[medians['size']>=10].reset_index().to_numpy(dtype=float)
    out = dict(occupied=len(medians), cells=len(tab), values=tab, n=int(tab[:,5].sum()),
               blocks=_strength(tab[:,6]))
    if len(tab):
        r1 = _rms(tab[:,1:3])
        r2 = _rms(tab[:,3:5])
        out.update(J=r1,T=r2,improvement=1-r2/r1 if r1 else None,
                   improved=(norm(tab[:,3:5])<norm(tab[:,1:3])).sum())
    return out


def _weighted(a,w):
    total = np.sum(w)
    out = dict(n=int(np.count_nonzero(w)), effective=_eff(w))
    if total>0 and out['n']>=5:
        for key in ('J','T'):
            x = _matrix(a,key)
            out[key] = dict(median=med(x,w), p68=quant(norm(x),w,.68), over20=w@(norm(x)>20)/total)
    return out


def _match(a, stars):
    """Weights normalised to unit mean among supported QSOs, clipped once."""
    def key(o):
        return (np.floor((o.r-21)*2).astype(int)*16 + o.col*4
                + o.sdss_runs.gt(1).astype(int)*2 + o.span_years.ge(15).astype(int))
    qp, sp = key(a), key(stars)
    nc, ns = qp.value_counts(), sp.value_counts()
    shared = nc.index.intersection(ns.index)
    qn, sn = int(nc.loc[shared].sum()), int(ns.loc[shared].sum())
    out = dict(qso=len(a), stars=len(stars), q_supported=qn, star_supported=sn,
               common_cells=len(shared), star_empty=len(ns)-len(shared),
               q_empty=len(nc)-len(shared))
    if qn and sn:
        w = (qp.map(ns).fillna(0)/qp.map(nc)*qn/sn).to_numpy(float)
        u = np.where(w>0, np.clip(w,.2,5),0)
        out.update(lower=((w>0)&(w<.2)).sum(),upper=(w>5).sum(),
                   matched=_weighted(a,u), raw_supported=_weighted(a,(w>0).astype(float)))
        p = pd.Series(u,index=a.index).groupby(qp).sum().reindex(shared)/u.sum()
        out['residual_tv'] = .5*abs(p-ns.loc[shared]/sn).sum()
    return out


def _rank_draw(x, rows, bag, q):
    """Linear empirical quantile on each multiplicity-resampled array."""
    idx = np.argsort(x, kind='stable')
    v, g = x[idx], rows[idx]
    values = []
    for j in range(0,len(bag),32):
        m = np.cumsum(bag[j:j+32,g],axis=1,dtype=np.int64)
        r = (m[:,-1]-1)*q
        valid=m[:,-1]>0
        k=np.floor(r)
        i=(m>k[:,None]).argmax(1)
        h=(m>np.ceil(r)[:,None]).argmax(1)
        values.append(np.where(valid,v[i]+(r-k)*(v[h]-v[i]),np.nan))
    return np.concatenate(values)


def _ci(v, pair=False):
    return np.nanquantile(v,[.00625,.99375] if pair else [.025,.975],axis=0)


def _range_delete(a, key):
    """Remove one whole frozen cell or first run at a time. Do not use as a formal CI."""
    x = _matrix(a)
    vals=[]
    for ix in a.groupby(key,dropna=False).indices.values():
        if len(a)-len(ix)<5:
            continue
        y=np.delete(x,ix,axis=0)
        vals.append([*np.median(y,axis=0), np.percentile(norm(y),68), np.mean(norm(y)>20)])
    d=dict(n=len(vals))
    if vals:
        d.update(low=np.min(vals,axis=0),high=np.max(vals,axis=0))
    return d


def _curve(a):
    """v2.26 field statistic in a fixed, non-motion-based order, same origins for all three sizes."""
    u=a[['physical_id','origin','E','N']].copy()
    u['key']=pd.util.hash_pandas_object(u.physical_id,index=False)
    groups=[v[['E','N']].values[:20] for _,v in u.sort_values(['key','physical_id']).groupby('origin') if len(v)>=20]
    out=dict(nfield=len(groups))
    if groups:
        for n in (5,10,20):
            h=n//2
            z=np.asarray(groups,dtype=float)[:,:n]
            m=z.mean(1)
            d=(z[:,:h].mean(1)-z[:,h:].mean(1))*np.sqrt(h*(n-h))/n
            out[str(n)]=dict(mean=m.mean(0),rms=_rms(m),split=_rms(d),excess2=_rms(m)**2-_rms(d)**2)
    return out


def _interval(a,levels,bag,sky=None,full=False):
    """A shared RING8 bag for compared bins; no inferential claims for few groups."""
    out = dict(area=_strength(a.coarse),run=_strength(a.run), permission=False)
    if len(a)<5:
        return out
    x,j = _matrix(a),_matrix(a,'J')
    rows = levels.get_indexer(a.coarse)
    assert np.min(rows)>=0
    n=np.bincount(rows,minlength=len(levels))
    if full:
        out['delete_run']=_range_delete(a,'run')
        out['delete_block']=_range_delete(a,'coarse')
    ok=np.isfinite(a.obs_gi.to_numpy(dtype=float)) & np.isfinite(a.r.to_numpy(dtype=float))
    X=np.c_[np.ones(len(a)),a.r.to_numpy(dtype=float)-22,a.obs_gi.to_numpy(dtype=float)-.7][ok]
    out['trend_n']=len(X)
    trend = full and len(X)>=10 and np.linalg.matrix_rank(X)==3
    if trend:
        out['slopes']=np.linalg.lstsq(X,x[ok],rcond=None)[0][1:]
        out['over_point1']=np.abs(out['slopes'][0])>.1
    if min(out['area']['eff'],out['run']['eff']) < 5 or a.run.isna().any():
        return out
    out['permission']=True
    centre=np.column_stack([_rank_draw(v,rows,bag,.5) for v in x.T])
    out.update(median_ci=_ci(centre), joint_ci=_ci(centre,True))
    if not full:
        return out
    out['contains_zero']=(out['joint_ci'][0]<=0)&(out['joint_ci'][1]>=0)
    out['within_03']=np.max(abs(out['joint_ci']),axis=0)<=.3
    if trend:
        v=np.zeros((len(levels),3,5))
        np.add.at(v,rows[ok],X[:,:,None]*np.c_[X,x[ok]][:,None,:])
        w=(bag@v.reshape(len(levels),-1)).reshape(-1,3,5)
        good=np.linalg.matrix_rank(w[:,:,:3])==3
        if good.sum()>=.95*len(w):
            out['slope_ci']=_ci(np.linalg.solve(w[good,:,:3],w[good,:,3:])[:,1:])
    p=_rank_draw(norm(x),rows,bag,.68)
    pj=_rank_draw(norm(j),rows,bag,.68)
    def tails(y):
        t=np.bincount(rows,weights=norm(y)>20,minlength=len(levels))
        return (bag@t)/np.maximum(1,bag@n)
    ta,tj=tails(x),tails(j)
    out.update(p68_ci=_ci(p),tail_ci=_ci(ta),p68_delta_ci=_ci(p/pj-1),tail_delta_ci=_ci(ta-tj))
    out['protected']=bool(out['p68_delta_ci'][1]<=.03 and out['tail_delta_ci'][1]<=.002)
    if sky is not None and sky['blocks']['eff']>=5:
        tab=sky['values']
        rb=bag[:,levels.get_indexer(tab[:,6].astype(int))]
        gain=1-np.sqrt((rb@(norm(tab[:,3:5])**2))/(rb@(norm(tab[:,1:3])**2)))
        out['spatial_ci']=_ci(gain)
        out['spatial_gain']=sky['improvement']>=.1 and out['spatial_ci'][0]>0
    return out

def _layers(a):
    return dict(A=np.ones(len(a),bool), B=a.passes.eq(127).to_numpy(),
         C=(a.passes.eq(127)&a.r.ge(21)&a.r.lt(23)).to_numpy(),
         point=a.pointlike.to_numpy(),new=a.good.to_numpy(),stars=a.candidate.to_numpy())


def _subsets(a):
    return dict(single=a.sdss_runs.eq(1),multi=a.sdss_runs.gt(1),
        n1=a.nsc_nights.eq(1),n2_4=a.nsc_nights.between(2,4),n5=a.nsc_nights.ge(5),
        c0=a.col.eq(0),c1=a.col.eq(1),c2=a.col.eq(2),no_colour=a.col.eq(3),
        short=a.span_years.lt(10),mid=a.span_years.between(10,15,inclusive='left'),long=a.span_years.ge(15),
        supported=a.status.eq('processed'),fallback=a.status.isin(['partial','no_local']),
        lever_low=a.lever.le(.8),lever_high=a.lever.gt(.8),
        crowded=a.competition, isolated=~a.competition)


def _bands(a):
    return {'bright':a.r.lt(21), '21':a.r.between(21,22,inclusive='left'),
            '22':a.r.between(22,23,inclusive='left'), 'faint':a.r.ge(23), 'unknown':a.r.isna(),
            **{'h'+str(h):a.r.between(h,h+.5,inclusive='left') for h in (21.,21.5,22.,22.5)}}


def _population(a):
    """All identities, no PM cut. Quality and high-speed counts are independent diagnostics."""
    l=_layers(a)
    l.update(spec=a.spec.to_numpy(),both_selections=l['B']&l['new'],
             star_new=l['stars']&l['new'], star_B=l['stars']&l['B'],
             training=a.reference_used.to_numpy(),held=a.held.to_numpy())
    # Avoid a large 2D mask per source and stratum.
    lm=np.stack(list(l.values()),1).astype(bool)
    speed=(np.hypot(a.E,a.N)>100).to_numpy()
    count=lambda take: lm[np.asarray(take,dtype=bool)].sum(0)
    groups={k:count(np.asarray(v)) for k,v in {**_bands(a),**_subsets(a)}.items()}
    for key,flag in (('single',a.sdss_runs.eq(1)),('multi',a.sdss_runs.gt(1))):
        for band, mask in _bands(a).items():
            groups[band+'/'+key]=count((flag & mask).to_numpy())
    fast={k:count(speed&v.to_numpy()) for k,v in
          dict(crowded=a.competition,reference=a.reference_used,lever=a.lever.gt(.8),sparse=a.sdss_runs.eq(1)).items()}
    stars=a[a.candidate]
    c=stars.groupby('origin').size().values
    return dict(columns=list(l),total=lm.sum(0), by=groups, statuses=a.status.value_counts().to_dict(),
                fast=count(speed),fast_by=fast,stellar_origins=len(c),
                stars_per_origin=np.percentile(c,[0,10,50,90,100]) if len(c) else None,
                bins='r <21; half-mag; >=23; unknown. g-i <.5, .5 to <1.5, >=1.5, missing. years <10, 10 to <15, >=15.')


def score(df,root):
    """Score an entire committed footprint, not a downsample by merit. No state changes."""
    import healpy as hp
    assert df.physical_id.is_unique
    cols = ('physical_id origin r obs_gi ra_deg dec_deg pointlike passes competition reference_used '
            'holdout_reference held sd6 star run sdss_runs nsc_nights span_years pm_e pm_n '
            'E N ve vn en lever status').split()
    # Keep this compact: no member lists or 48-realisation arrays in this readout.
    f=df[cols].reset_index(drop=True)
    assert f.columns.is_unique
    labels,sig=_bind(f,root)
    for k in labels:
        f[k]=labels[k]
    del labels
    for k in ('r','obs_gi','star','span_years','pm_e','pm_n','E','N','ve','vn','en','lever'):
        f[k]=f[k].astype(float)
    for k in ('sdss_runs','nsc_nights','passes'):
        assert f[k].notna().all()
        f[k]=f[k].astype(int)
    for k in ('held','sd6','pointlike','competition','reference_used','holdout_reference'):
        f[k]=f[k].fillna(k in ('competition','reference_used','holdout_reference')).astype(bool)
    f['col']=np.searchsorted([.5,1.5],f.obs_gi,side='right')
    f.loc[~np.isfinite(f.obs_gi),'col']=3
    f['good']=f.status.eq('processed') & f.lever.le(.8)
    f['candidate']=f.pointlike & f.sd6 & f.star.ge(.8) & ~(
          f.spec | f.competition | f.reference_used | f.holdout_reference | f.held)
    f['old']=f.seen25|f.seen26
    ok=f.status.isin(['processed','partial','no_local'])
    assert np.isfinite(f.loc[ok,['E','N','pm_e','pm_n','ve','vn','en']].to_numpy()).all()
    out=dict(fingerprints=sig, n=len(f), solved=int(ok.sum()), population=_population(f),
        prior=dict(seen25=f.seen25.sum(),seen26=f.seen26.sum(),both=(f.seen25&f.seen26).sum(),
                   labelled=f.role.ne('other').sum(),reserved=f.reserve.sum(),train=f.trained.sum(),
                   by_role=f.groupby(['role','old','spec','reserve']).size().to_dict()))
    keep=ok & ~f.competition & ~f.reference_used & ~f.trained & ~f.reserve
    g=f[keep & f.role.isin(['test','control','galaxy','dev']) & (f.spec|f.role.eq('galaxy'))].copy()
    # No on-disk identity keys pass into public output.
    for name,level in [('cell',32),('coarse',8)]:
        g[name]=hp.ang2pix(level,g.ra_deg.to_numpy(float),g.dec_deg.to_numpy(float),lonlat=True)
    stars=f[ok&f.candidate][['r','col','sdss_runs','span_years']]
    del f
    q=g[g.spec]
    held=g[g.role.eq('galaxy') & ~g.spec]
    nxt=q[q.role.eq('test') & ~q.old]
    primary=nxt[nxt.pointlike]
    out['flow']=dict(clean_spec=len(q), prior=q.old.sum(), fresh=len(nxt), point=len(primary),
                     control=(q.role.eq('control')&~q.old).sum(), held=len(held), held_fresh=(~held.old).sum())
    other=q[q.role.eq('test') & q.old]
    pools=dict(known_confirmed=primary[primary.confirmed],other_test=primary[~primary.confirmed],fresh=primary,test_all=nxt,test_B=nxt[nxt.passes.eq(127)],
               point_B=primary[primary.passes.eq(127)],point_new=primary[primary.good],
               replay=other[other.pointlike],control=q[q.role.eq('control')&~q.old&q.pointlike],
               old_control=q[q.role.eq('control')&q.old&q.pointlike],dev=q[q.role.eq('dev') & q.pointlike],
               galaxy=held[~held.old],old_galaxy=held[held.old],nonpoint=nxt[~nxt.pointlike])
    summary={}
    interval={}
    spatial={}
    weights={}
    means={}
    inclusion={}
    levels=pd.Index(np.unique(nxt.coarse))
    bag=np.random.default_rng(227).multinomial(len(levels),np.full(len(levels),1./len(levels)),1000) if len(levels) else None
    for name,p in pools.items():
        for band,mask in _bands(p).items():
            a=p[mask]
            key=name+'/'+band
            summary[key]=_stats(a)
            main=band in ('21','22')
            if name=='fresh' and main:
                spatial[band]=_maps(a)
                weights[band]=dict(equal_cell=_weighted(a,1./a.groupby('cell').physical_id.transform('size').values),
                                   stellar=_match(a,stars[(stars.r>=int(band))&(stars.r<int(band)+1)]))
                means[band]=_curve(a)
            if name in ('fresh','point_B','point_new','test_B') and len(a):
                interval[key]=_interval(a,levels,bag,spatial.get(band) if name=='fresh' else None,
                                        full=main or name=='fresh')
            if name in ('fresh','point_B','point_new','test_B','test_all','galaxy'):
                for sub,sel in _subsets(a).items():
                    if main or sub in ('single','multi'):
                        summary[key+'/'+sub]=_stats(a[sel])
            if name=='fresh' and main:
                for k,v in a.groupby('coarse'):
                    summary[key+'/ring8_'+str(k)]=_stats(v)
                for sub,sel in (('single',a.sdss_runs.eq(1)),('multi',a.sdss_runs.gt(1))):
                    interval[key+'/'+sub]=_interval(a[sel],levels,bag,full=True)
    for band in ('21','22'):
        a=spatial[band]
        t=summary['fresh/'+band]
        if a['n']>t['n']:
            raise ValueError('sky count exceeds population')
        inclusion[band]=dict(under10=t['n']-a['n'],thin_cells=a['occupied']-a['cells'])
    can=all(interval.get('fresh/'+m,{}).get('permission',False) for m in ('21','22'))
    comparison=_cell_pair(spatial['21']['values'],spatial['22']['values'],227,1000,infer=can)
    out['curves']=_curves(primary)
    out.update(summary=summary, interval=interval, maps=spatial, standard=weights,
               fields=means, holes=inclusion, common=comparison)
    return _public(out)

def _curves(a):
    """Fixed diagnostics for the accepted trajectories. Counts, not row-level data."""
    a=a[a.r.between(21.,23.,inclusive='left')]
    x=np.linspace(21,23,21)
    y=np.arange(-25.,26.)
    out=dict(n=len(a),mag=x,pm=y,density=[],steps=np.arange(0.,40.5,.5),
             sigma=np.linspace(.05,3.,60),profiles={})
    if len(a)>=10:
        for v in _matrix(a).T:
            out['density'].append(np.histogram2d(a.r,v,bins=(x,y))[0].astype(int))
    for m in ('21','22'):
        b=a[a.r.between(int(m),int(m)+1,inclusive='left')]
        for mult in ('single','multi'):
            h=b[(b.sdss_runs>1)==(mult=='multi')]
            if len(h)<5:
                continue
            j,t=_matrix(h,'J'),_matrix(h)
            v=h[['ve','vn','en']].to_numpy(float)
            d=(t[:,0]**2*v[:,1]+t[:,1]**2*v[:,0]-2*t[:,0]*t[:,1]*v[:,2])/(v[:,0]*v[:,1]-v[:,2]**2)
            def surv(a):return len(a)-np.searchsorted(np.sort(norm(a)),out['steps'],side='right')
            out['profiles'][m+'/'+mult]=dict(n=len(h),J=surv(j),T=surv(t),
                inside=np.searchsorted(np.sort(np.sqrt(np.clip(d,0,None))),out['sigma'],side='right'))
    return out
