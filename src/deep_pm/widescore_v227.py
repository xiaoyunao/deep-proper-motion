"""One exact streaming readout of a signed v2.27 catalogue.

Run ``python -m deep_pm.widescore_v227`` after signing. Only aggregate
score.json is published. No parquet, role file or model is modified.
Population counts and the stellar standardisation histogram are additive;
non-additive statistics use whole evaluation pools, never partition medians.
The only release-sized buffer is the packed 32-byte identity ledger (7.83 GiB
for full A), checked and dropped before inferential statistics.
"""
from collections import Counter, deque
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import time

if __name__=='__main__':
    # Set before NumPy import. No extra threadpoolctl dependency on compute nodes.
    for variable in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
        os.environ[variable] = '1'

import numpy as np
import pandas as pd

from . import score_v227 as ref
from .catalogue_v227 import Catalogue
from .metrics_v226 import norm


_COLS = ("physical_id origin r obs_gi ra_deg dec_deg pointlike passes competition reference_used "
         "holdout_reference held sd6 star run sdss_runs nsc_nights span_years pm_e pm_n "
         "E N ve vn en lever status nights baseline runs spec historical_role").split()
_FLAGS = "spec reserve trained confirmed seen25 seen26".split()
_PANEL = ("physical_id origin r obs_gi ra_deg dec_deg pointlike passes competition run sdss_runs "
          "nsc_nights span_years pm_e pm_n E N ve vn en lever status role old spec confirmed col good").split()


def _roles(root):
    """Same three immutable inputs and left-join semantics as score_v227._bind.

    Build the sparse dimension once, including previously seen identities absent
    from v2.24. No outcomes or motions are read from the older T catalogue.
    """
    root = Path(root)
    r,p,u = (root/f'v2.{v}' for v in (24,25,26))
    assert ref._sha(u/'solution.json') == 'cca228c0408d53e097485d593c2ee6d818885c34006c223dc2dd29083f0a0c24'
    ix = json.loads((u/'solution.json').read_text())
    sig = dict(role=json.loads((r/'public/roles.json').read_text())['hashes'][1],
               seen25=json.loads((p/'public/prepare.json').read_text())['sha'],
               seen26=ix['sha'][ix['index']])
    assert sig['role']=='e76e174201b36f8a3484e23a85134a5ca2eeb6787463a1cbb2cb973081053531'
    assert sig['seen25']=='af5d70e6dbc63d0e66b61362d4ac394454d75bd218ebf69f06d8176befbf5085'
    files = dict(role=r/'private_roles.parquet', seen25=p/'roles.parquet', seen26=u/ix['index'])
    for name,path in files.items():
        if ref._sha(path) != sig[name]:
            raise ValueError('old role fingerprint mismatch: ' + name)
    a = pd.read_parquet(files['role'],columns=['physical_id','role',*_FLAGS[:4]]).set_index('physical_id')
    assert a.index.is_unique and not a.index.hasnans
    old = {k:pd.Index(pd.read_parquet(files[k],columns=['physical_id']).physical_id)
           for k in ('seen25','seen26')}
    assert all(idx.is_unique and not idx.hasnans for idx in old.values())
    union = old['seen25'].union(old['seen26'],sort=False)
    extra = union[~union.isin(a.index)]
    if len(extra):
        b = pd.DataFrame(False,index=extra,columns=_FLAGS[:4])
        b['role'] = 'other'
        a = pd.concat([a,b])
    for k,idx in old.items():
        ix = a.index.get_indexer(idx)
        assert (ix>=0).all()
        values = np.zeros(len(a),bool)
        values[ix] = True
        a[k] = values
    a['role'] = a.role.astype(object).fillna('other')
    for k in _FLAGS:
        a[k] = a[k].fillna(False).astype(bool)
    # Initialise the hash index before concurrent read-only lookups.
    assert a.index.is_unique
    return a,sig


def _keys(ids):
    """All production IDs are full, lower-case hex member hashes."""
    if ids.isna().any() or not ids.is_unique:
        raise ValueError('invalid identity in signed partition')
    # Validate length per key, not merely total concatenated byte length.
    text = ''.join(ids)
    if (len(text)!=64*len(ids) or any(len(s)!=64 for s in ids)
            or text.lower()!=text):
        raise ValueError('unexpected v2.23 member hash')
    raw = bytes.fromhex(text)
    if len(raw)!=32*len(ids):
        raise ValueError('invalid v2.23 member hash')
    return np.frombuffer(raw,'V32')


def _unique(ids):
    """Sort one word first. Resolve every prefix collision on all 256 bits."""
    prefix = ids.view(np.uint64).reshape(-1,4)[:,0]
    a = np.sort(prefix)
    repeats = a[1:][a[1:]==a[:-1]]
    if len(repeats):
        del a
        wanted = np.unique(repeats)
        # Bound scratch even when many prefixes recur.
        matches = []
        for i in range(0,len(ids),1_000_000):
            s = slice(i,i+1_000_000)
            hit = np.isin(prefix[s],wanted)
            if hit.any():
                matches.append(ids[s][hit])
        keys = np.concatenate(matches)
        if len(np.unique(keys))!=len(keys):
            raise ValueError('duplicate cross-partition identity')


def _colour_bin(o):
    return (np.floor((o.r-21)*2).astype(int)*16 + o.col*4
            + o.sdss_runs.gt(1).astype(int)*2 + o.span_years.ge(15).astype(int))


def _reduce_batch(a,labels):
    """Return an additive census, packed IDs, and just the validation objects."""
    f = a.reset_index(drop=True)
    ids = _keys(f.physical_id)
    delta = (f.baseline-f.span_years).abs()
    parity = dict(nights=int(f.nights.ne(f.nsc_nights).sum()),
                  max_abs_years=float(delta.max()))
    parity['span_over_1e-6yr'] = int((delta>1.e-6).sum())
    assert np.array_equal(f.runs,f.sdss_runs)
    f['nsc_nights'],f['span_years'] = f.nights,f.baseline
    ix = labels.index.get_indexer(f.physical_id)
    absent = ix<0
    for k in ['role',*_FLAGS]:
        z = labels[k].to_numpy()[ix]
        z[absent] = 'other' if k=='role' else False
        if k=='spec':
            assert np.array_equal(z,f.spec)
        if k=='role':
            assert np.array_equal(z,f.historical_role)
        f[k] = z
    assert not (f.held.fillna(False)&f.role.eq('other')).any()
    for k in ('r','obs_gi','star','span_years','pm_e','pm_n','E','N','ve','vn','en','lever'):
        f[k] = f[k].astype(float)
    for k in ('sdss_runs','nsc_nights','passes'):
        assert f[k].notna().all()
        f[k] = f[k].astype(int)
    for k in ('held','sd6','pointlike','competition','reference_used','holdout_reference'):
        f[k] = f[k].fillna(k in ('competition','reference_used','holdout_reference')).astype(bool)
    f['col'] = np.searchsorted([.5,1.5],f.obs_gi,side='right')
    f.loc[~np.isfinite(f.obs_gi),'col'] = 3
    f['good'] = f.status.eq('processed') & f.lever.le(.8)
    f['candidate'] = f.pointlike & f.sd6 & f.star.ge(.8) & ~(
        f.spec | f.competition | f.reference_used | f.holdout_reference | f.held)
    f['old'] = f.seen25|f.seen26
    ok = f.status.isin(['processed','partial','no_local'])
    assert np.isfinite(f.loc[ok,['E','N','pm_e','pm_n','ve','vn','en']].to_numpy()).all()
    prior = dict(seen25=f.seen25.sum(),seen26=f.seen26.sum(),both=(f.seen25&f.seen26).sum(),
                 labelled=f.role.ne('other').sum(),reserved=f.reserve.sum(),train=f.trained.sum())
    by_role = f.groupby(['role','old','spec','reserve']).size().to_dict()
    population = ref._population(f)
    origins = f.loc[f.candidate,'origin'].value_counts().to_dict()
    stars = f.loc[ok&f.candidate&f.r.ge(21)&f.r.lt(23),['r','col','sdss_runs','span_years']]
    histogram = _colour_bin(stars).value_counts().to_dict()
    keep = ok & ~f.competition & ~f.reference_used & ~f.trained & ~f.reserve
    take = keep & f.role.isin(['test','control','galaxy','dev']) & (f.spec|f.role.eq('galaxy'))
    panel = f.loc[take,_PANEL].copy()
    return (ids,int(ok.sum()),parity,prior,by_role,population,origins,histogram,panel)


def _stream(cat,labels,workers,batch_size):
    """Return in signed order, keeping at most `workers` partitions in flight."""
    def one(name):
        rows = [_reduce_batch(a,labels) for a in cat.iter_parts(columns=_COLS,
                partitions=[name],batch_size=batch_size)]
        assert sum(len(t[0]) for t in rows)==cat.records[name]['n']
        return rows
    names = iter(sorted(cat.records))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        queue = deque()
        for name in names:
            queue.append(pool.submit(one,name))
            if len(queue)>=workers:
                yield from queue.popleft().result()
        while queue:
            yield from queue.popleft().result()


def _collect(cat,labels,workers,batch_size):
    ids = np.empty(int(cat.meta['n']),dtype='V32')
    offset = solved = 0
    parity = Counter()
    prior,roles,origins,stars,states = (Counter() for _ in range(5))
    population = None
    panels = []
    started = time.monotonic()
    for i,batch in enumerate(_stream(cat,labels,workers,batch_size)):
        key,n,delta,p,by_role,pop,counts,hist,g = batch
        ids[offset:offset+len(key)] = key
        offset += len(key)
        solved += n
        parity['nights'] += delta['nights']
        parity['span_over_1e-6yr'] += delta['span_over_1e-6yr']
        if np.isfinite(delta['max_abs_years']):
            parity['max_abs_years'] = max(parity['max_abs_years'],delta['max_abs_years'])
        prior.update(p)
        roles.update(by_role)
        states.update(pop['statuses'])
        origins.update(counts)
        stars.update(hist)
        if population is None:
            population = pop
        else:
            assert population['columns']==pop['columns']
            for k in ('total','fast'):
                population[k] += pop[k]
            for k in ('by','fast_by'):
                for sub,value in pop[k].items():
                    population[k][sub] += value
        if len(g) or not panels:
            panels.append(g)
        if (i+1)%100==0:
            print('widescore',i+1,offset,round(time.monotonic()-started,1),flush=True)
    assert offset==cat.meta['n']==solved==sum(roles.values())==sum(states.values())
    _unique(ids)
    del ids
    counts = np.array(list(origins.values()))
    population.update(statuses=dict(states),stellar_origins=len(counts),
                      stars_per_origin=np.percentile(counts,[0,10,50,90,100]) if len(counts) else None)
    assert population['total'][0]==offset
    info = dict(n=offset,solved=solved,population=population,prior=dict(**prior,by_role=dict(roles)),
                vs_parent=dict(parity))
    return info,pd.concat(panels,ignore_index=True),pd.Series(dict(stars),dtype='int64')


def _match(a,ns):
    """Frozen stellar balancing using only the sufficient counts on shared cells."""
    qp = _colour_bin(a)
    nc = qp.value_counts()
    shared = nc.index.intersection(ns.index)
    qn,sn = int(nc.loc[shared].sum()),int(ns.loc[shared].sum())
    out = dict(qso=len(a),stars=int(ns.sum()),q_supported=qn,star_supported=sn,
               common_cells=len(shared),star_empty=len(ns)-len(shared),q_empty=len(nc)-len(shared))
    if qn and sn:
        w = (qp.map(ns).fillna(0)/qp.map(nc)*qn/sn).to_numpy(float)
        u = np.where(w>0,np.clip(w,.2,5),0)
        out.update(lower=((w>0)&(w<.2)).sum(),upper=(w>5).sum(),
                   matched=ref._weighted(a,u),raw_supported=ref._weighted(a,(w>0).astype(float)))
        p = pd.Series(u,index=a.index).groupby(qp).sum().reindex(shared)/u.sum()
        out['residual_tv'] = .5*abs(p-ns.loc[shared]/sn).sum()
    return out


def _rank_draw(x,rows,bag,q):
    """Exact rank search using contiguous segments of the sorted sample.

    Compute the block multiplicity up to each segment boundary first. Only
    inspect the two segments bracketing the requested order statistics in
    each draw. Integral counts are exactly representable as float64 here.
    """
    if len(x)<1024:
        return ref._rank_draw(x,rows,bag,q)
    order = np.argsort(x,kind='stable')
    v,g = x[order],rows[order]
    width = 1024
    bins = np.arange(len(g))//width
    k = bag.shape[1]
    counts = np.bincount(bins*k+g,minlength=(bins[-1]+1)*k).reshape(-1,k)
    cum = np.cumsum(bag.astype(float)@counts.T,axis=1)
    size = cum[:,-1]
    valid = size>0
    r = (size-1)*q
    target = np.stack([np.floor(r),np.ceil(r)])
    estimates = np.empty_like(target)
    for j in range(0,len(bag),64):
        chunk = slice(j,j+64)
        w = bag[chunk]
        t = target[:,chunk]
        at = (cum[chunk][None,:,:]>t[:,:,None]).argmax(2)
        draw = np.arange(len(w))
        left = np.where(at>0,cum[chunk][draw,at-1],0)
        pos = at[:,:,None]*width + np.arange(width)
        rank = w[draw[:,None],g[np.minimum(pos,len(v)-1)]].cumsum(axis=2)
        offset = (rank>(t-left)[:,:,None]).argmax(2)
        estimates[:,chunk] = v[at*width+offset]
    lo,hi = estimates
    return np.where(valid,lo+(r-target[0])*(hi-lo),np.nan)


def _range_delete(a,key):
    """Exact leave-one-group summaries without copying the full array per group."""
    x = ref._matrix(a)
    r = norm(x)
    n = len(x)
    groups = [ix for ix in a.groupby(key,dropna=False).indices.values() if n-len(ix)>=5]
    if not groups:
        return dict(n=0)
    tails = r>20
    total = int(tails.sum())
    vals = np.empty((len(groups),4))
    vals[:,3] = [(total-int(tails[ix].sum()))/(n-len(ix)) for ix in groups]
    for col,v in enumerate((x[:,0],x[:,1],r)):
        order = np.argsort(v,kind='stable')
        rank = np.empty_like(order)
        rank[order] = np.arange(n)
        z = v[order]
        for i,ix in enumerate(groups):
            # Missing entries before retained rank t have adjusted rank <= t.
            gap = np.sort(rank[ix])-np.arange(len(ix))
            target = (n-len(ix)-1)*(.68 if col==2 else .5)
            lo,hi = int(np.floor(target)),int(np.ceil(target))
            left = z[lo+np.searchsorted(gap,lo,side='right')]
            right = z[hi+np.searchsorted(gap,hi,side='right')]
            p = target-lo
            if col<2:
                vals[i,col] = (left+right)*.5
            else:
                vals[i,col] = (left+(right-left)*p if p<.5 else right-(right-left)*(1-p))
    return dict(n=len(groups),low=vals.min(0),high=vals.max(0))


# Frozen interval gates from score_v227 with exact, bounded rank operations above.
def _interval(a,levels,bag,sky=None,full=False):
    """A shared RING8 bag for compared bins; no inferential claims for few groups."""
    out = dict(area=ref._strength(a.coarse),run=ref._strength(a.run), permission=False)
    if len(a)<5:
        return out
    x,j = ref._matrix(a),ref._matrix(a,'J')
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
    out.update(median_ci=ref._ci(centre), joint_ci=ref._ci(centre,True))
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
            out['slope_ci']=ref._ci(np.linalg.solve(w[good,:,:3],w[good,:,3:])[:,1:])
    p=_rank_draw(norm(x),rows,bag,.68)
    pj=_rank_draw(norm(j),rows,bag,.68)
    def tails(y):
        t=np.bincount(rows,weights=norm(y)>20,minlength=len(levels))
        return (bag@t)/np.maximum(1,bag@n)
    ta,tj=tails(x),tails(j)
    out.update(p68_ci=ref._ci(p),tail_ci=ref._ci(ta),p68_delta_ci=ref._ci(p/pj-1),tail_delta_ci=ref._ci(ta-tj))
    out['protected']=bool(out['p68_delta_ci'][1]<=.03 and out['tail_delta_ci'][1]<=.002)
    if sky is not None and sky['blocks']['eff']>=5:
        tab=sky['values']
        rb=bag[:,levels.get_indexer(tab[:,6].astype(int))]
        gain=1-np.sqrt((rb@(norm(tab[:,3:5])**2))/(rb@(norm(tab[:,1:3])**2)))
        out['spatial_ci']=ref._ci(gain)
        out['spatial_gain']=sky['improvement']>=.1 and out['spatial_ci'][0]>0
    return out

def _evaluate(out,g,stars):
    """Frozen pools in catalogue order. stars is the exact 64-cell target histogram."""
    import healpy as hp
    for name,level in [('cell',32),('coarse',8)]:
        g[name]=hp.ang2pix(level,g.ra_deg.to_numpy(float),g.dec_deg.to_numpy(float),lonlat=True)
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
        for band,mask in ref._bands(p).items():
            a=p[mask]
            key=name+'/'+band
            summary[key]=ref._stats(a)
            main=band in ('21','22')
            if name=='fresh' and main:
                spatial[band]=ref._maps(a)
                weights[band]=dict(equal_cell=ref._weighted(a,1./a.groupby('cell').physical_id.transform('size').values),
                                   stellar=_match(a,stars[stars.index//32==int(band)-21]))
                means[band]=ref._curve(a)
            if name in ('fresh','point_B','point_new','test_B') and len(a):
                interval[key]=_interval(a,levels,bag,spatial.get(band) if name=='fresh' else None,
                                        full=main or name=='fresh')
            if name in ('fresh','point_B','point_new','test_B','test_all','galaxy'):
                for sub,sel in ref._subsets(a).items():
                    if main or sub in ('single','multi'):
                        summary[key+'/'+sub]=ref._stats(a[sel])
            if name=='fresh' and main:
                for k,v in a.groupby('coarse'):
                    summary[key+'/ring8_'+str(k)]=ref._stats(v)
                for sub,sel in (('single',a.sdss_runs.eq(1)),('multi',a.sdss_runs.gt(1))):
                    interval[key+'/'+sub]=_interval(a[sel],levels,bag,full=True)
    for band in ('21','22'):
        a=spatial[band]
        t=summary['fresh/'+band]
        if a['n']>t['n']:
            raise ValueError('sky count exceeds population')
        inclusion[band]=dict(under10=t['n']-a['n'],thin_cells=a['occupied']-a['cells'])
    can=all(interval.get('fresh/'+m,{}).get('permission',False) for m in ('21','22'))
    comparison=ref._cell_pair(spatial['21']['values'],spatial['22']['values'],227,1000,infer=can)
    out['curves']=ref._curves(primary)
    out.update(summary=summary, interval=interval, maps=spatial, standard=weights,
               fields=means, holes=inclusion, common=comparison)
    return ref._public(out)


def score(cat,root,workers=None,batch_size=131072):
    """Read a complete signed catalogue, never a population pre-filter."""
    if not __debug__:
        raise RuntimeError('assertions required for signed readout')
    if workers is None:
        workers = max(1,min(10,int(os.environ.get('NCPU','4'))-1))
    if not 1<=workers<=16 or not 1<=batch_size<=262144:
        raise ValueError('unsafe workers or batch size')
    labels,sig = _roles(root)
    print('widescore: signed labels',len(labels),'readers',workers,flush=True)
    out,panel,hist = _collect(cat,labels,workers,batch_size)
    del labels
    print('widescore: census',out['n'],'evaluation',len(panel),flush=True)
    parity = out.pop('vs_parent')
    out.update(fingerprints=sig,release=cat.signature)
    result = _evaluate(out,panel,hist)
    result['vs_parent'] = parity
    return result


def score_main():
    from .count_v227 import guard,write,U,B
    import pyarrow as pa
    guard()
    cat = Catalogue(U/'release.json')
    cpus = int(os.environ['NCPU'])
    pa.set_cpu_count(min(8,cpus))
    pa.set_io_thread_count(min(4,cpus))
    ans = score(cat,B)
    if Catalogue(U/'release.json').signature!=cat.signature:
        raise ValueError('signed release changed during readout')
    write('score',ans)
    print('score',ans['flow'],flush=True)


if __name__=='__main__':
    score_main()
