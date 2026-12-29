"""Bounded-memory independent readback of a signed T production snapshot.

Run on a CPU node with python -m deep_pm.wideaudit_v227. Read-only inputs.
The first projection only takes cohort and structural-QA columns. Full vectors
and native inputs are scanned by partition; only probe rows leave a worker.
No additional cut or PM correction is made.
"""
from collections import Counter, defaultdict
from pathlib import Path
import gc
import hashlib
import heapq
import json
import os
import shutil
import tempfile
import time
from multiprocessing import get_context

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from .catalogue_v227 import Catalogue, candidates, _stamp
from .io import digest, read_summary, json_default
from .split_v227 import sample, report

K = 384
CTX = get_context('fork')
COLS = ('physical_id sd6 star pointlike reference_used competition held holdout_reference '
        'spec runs r key_id status edge nfit obs_gi ve vn component').split()
READ = ('physical_id status nfit ra dec E N pmra pmdec cov parts response runs sdss_runs '
        'nights lever passes layer_b layer_c r origin key_id edge owner_cell component '
        'active_s active_n early error_available').split()


def _init():
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)


def _ids(x):
    return pd.util.hash_pandas_object(x, index=False, categorize=False).to_numpy('uint64')


def _path(key):
    p = (CAT.root / CAT.records[key]['path']).resolve()
    p.relative_to(CAT.root)
    return p


def _narrow(key):
    path = _path(key)
    stamp = _stamp(path)
    rows = pq.ParquetFile(path).read(columns=COLS, use_threads=False).to_pandas(use_threads=False)
    assert len(rows)==CAT.records[key]['n'] and rows.physical_id.notna().all()
    start = OFFSETS[key]
    np.frombuffer(HASHES,dtype='uint64',count=len(rows),offset=start*8)[:] = _ids(rows.physical_id)
    pos = ROLES.get_indexer(rows.physical_id)
    assert np.array_equal(rows.spec.values,pos>=0)
    ok = pos>=0
    ok[ok] = ADMIT[pos[ok]]
    eligible = candidates(rows) & ~rows.spec
    q = ~rows.competition & ~rows.reference_used & ok & rows.pointlike
    kind = np.select([x.fillna(False).to_numpy(bool) for x in (eligible,q)],['star','qso'],default='other')
    take = (kind!='other') & rows.r.between(21.,23.,inclusive='left').to_numpy(bool)
    f = rows.loc[take,['physical_id','r','runs']].copy()
    f['kind'] = kind[take]
    picks = {}
    for k,t in f.groupby(['kind',np.floor(f.r*2)/2, f.runs.gt(1)]):
        rank = ((hashlib.sha256(('227/'+str(i)).encode()).digest(),i,key) for i in t.physical_id)
        picks[k] = (len(t),heapq.nsmallest(K,rank))
    # Structural checks deliberately excluded from the statistical estimator.
    extra = rows.groupby([rows.key_id.lt(0),'status','edge','component'],sort=False).head(1)
    longest = list(rows.nlargest(8,'nfit')[['physical_id','nfit']].itertuples(index=False,name=None))
    missing = list(rows.loc[rows.obs_gi.isna(),'physical_id'].head(10))
    high = list(rows.loc[rows.ve+rows.vn>200,'physical_id'].head(20))
    if not len(extra):
        extra = rows.iloc[:1]
    assert stamp == _stamp(path)
    return key,stamp,picks,list(extra.physical_id),longest,missing,high


def _distinct(hashes):
    # A duplicate always yields the same deterministic 64-bit screen. Resolve
    # collisions by the original unabridged identities, never by a digest count.
    hashes.sort()
    twice = hashes[1:][hashes[1:]==hashes[:-1]]
    if not len(twice):
        return 0
    names = []
    for key in CAT.records:
        ids = pq.ParquetFile(_path(key)).read(columns=['physical_id'],use_threads=False).to_pandas(use_threads=False).physical_id
        names.extend(ids[np.isin(_ids(ids),twice)])
    if len(names)!=len(set(names)) or len(names)<len(twice)+1:
        raise ValueError('duplicate or changed master identity')
    return len(twice)


def _choose(root,nproc):
    from .score_v227 import _bind
    from .catalogue_v223 import verified
    global HASHES, OFFSETS, ROLES, ADMIT
    sig = read_summary(root/'v2.24/public/roles.json')['hashes'][1]
    path = verified(root/'v2.24/private_roles.parquet',sig)
    a = pd.read_parquet(path,columns=['physical_id'],filters=[('spec','==',True)],use_threads=False).assign(held=False)
    meta, lineage = _bind(a,root)
    assert meta.spec.all()
    ROLES = pd.Index(a.physical_id)
    assert ROLES.is_unique
    ADMIT = (meta.role.eq('test') & ~meta.trained & ~meta.reserve & ~meta.seen25 & ~meta.seen26).to_numpy(bool)
    del a,meta
    OFFSETS = {}
    n = 0
    for key, item in CAT.records.items():
        OFFSETS[key] = n
        n += item['n']
    assert n==CAT.meta['n']
    HASHES = CTX.RawArray('Q',n)
    pool_counts = Counter()
    by = defaultdict(list)
    extras = defaultdict(set)
    stamps = {}
    longest,missing,high = [],[],[]
    with CTX.Pool(nproc,initializer=_init) as pool:
        for key,stamp,picks,extra,top,miss,hi in pool.imap(_narrow, sorted(CAT.records)):
            stamps[key] = stamp
            extras[key].update(extra)
            longest.extend([(pid,nfit,key) for pid,nfit in top])
            missing.extend((pid,key) for pid in miss)
            high.extend((pid,key) for pid in hi)
            for k,(count,seq) in picks.items():
                pool_counts[k] += count
                by[k] = list(heapq.merge(by[k],seq))[:K]
            if len(stamps)%100==0:
                print('cohorts',len(stamps),len(CAT.records),flush=True)
    collisions = _distinct(np.frombuffer(HASHES,dtype='uint64'))
    del HASHES,OFFSETS,ROLES,ADMIT
    gc.collect()
    for pid,_,key in sorted(longest,key=lambda q:-q[1])[:8]:
        extras[key].add(pid)
    for pid,key in missing[:10]+high[:20]:
        extras[key].add(pid)
    counts,rows = [],[]
    for k in sorted(pool_counts):
        m = pool_counts[k]
        chosen = by[k]
        assert len(chosen)==min(K,m)
        counts.append([*k,m,len(chosen)])
        for _,pid,key in chosen:
            rows.append((pid,k[0],k[1],m/len(chosen)))
            extras[key].add(pid)
    selected = pd.DataFrame(rows,columns=['physical_id','kind_target','half','inv_pi'])
    assert selected.physical_id.is_unique
    np.testing.assert_allclose(selected.inv_pi.sum(),sum(pool_counts.values()))
    return selected,counts,extras,stamps,collisions,lineage


def _vectors(q,key,width):
    a = q.column(key)
    if a.null_count:
        raise ValueError('missing '+key)
    data = a.flatten().to_numpy(zero_copy_only=False)
    return data.reshape(len(q),width)


def _ground(path,ids,p,component):
    """All-row numerical checks, bounded Arrow batches, tiny sample retained."""
    f = pq.ParquetFile(path)
    compressed = uncompressed = 0
    for i in range(f.metadata.num_row_groups):
        rg = f.metadata.row_group(i)
        for j in range(rg.num_columns):
            col = rg.column(j)
            if col.path_in_schema.split('.')[0]=='response':
                compressed += col.total_compressed_size
                uncompressed += col.total_uncompressed_size
    ids0 = pa.array(list(ids),type=f.schema_arrow.field('physical_id').type)
    take = []
    keep = []
    # Additional scalar target and vector columns for the replay subset.
    read = list(dict.fromkeys(READ+['photo','member_sha','pm_e','pm_n','baseline','ve','vn','en']))
    for q in f.iter_batches(columns=read,batch_size=16384,use_threads=False):
        t = q.select([k for k in READ if k not in ('parts','response','cov')]).to_pandas(use_threads=False)
        assert t.component.eq(component).all() and t.error_available.all()
        assert np.isfinite(t[['ra','dec','E','N','lever']].to_numpy()).all()
        assert np.array_equal(t[['pmra','pmdec']],t[['E','N']])
        assert np.array_equal(t.layer_b,t.passes.eq(127))
        assert np.array_equal(t.layer_c,t.layer_b & t.r.between(21,23,inclusive='left'))
        assert np.array_equal(t.runs,t.sdss_runs) and t.runs.gt(0).all() and t.nights.gt(0).all()
        support = t.active_s+t.active_n
        assert np.array_equal(t.status,np.select([support==t.nfit,support==0],['processed','no_local'],default='partial'))
        assert t.active_s.between(0,t.early).all() and t.active_n.between(0,t.nfit-t.early).all()
        C = _vectors(q,'cov',16).reshape(-1,4,4)
        L = _vectors(q,'parts',80).reshape(-1,5,4,4)
        assert np.isfinite(C).all() and np.isfinite(_vectors(q,'response',192)).all()
        if not (np.allclose(L.sum(1),C,atol=1e-6,rtol=1e-7) and np.allclose(C,C.transpose(0,2,1),atol=1e-6,rtol=1e-7)):
            raise ValueError('covariance or symmetry failure')
        np.linalg.cholesky(C)
        for key,x in [('ve',C[:,1,1]),('vn',C[:,3,3]),('en',C[:,1,3])]:
            np.testing.assert_allclose(q.column(key).to_numpy(),x,atol=1e-6,rtol=1e-7)
        ok = pc.is_in(q.column('physical_id'),value_set=ids0)
        if pc.any(ok).as_py():
            take.append(q.filter(ok).to_pandas(use_threads=False))
        keep.append(t[['physical_id','nfit','early','origin','owner_cell','runs','key_id','edge','status',
                       'ra','dec','layer_b','layer_c']])
    g = pd.concat(take,ignore_index=True)
    t = pd.concat(keep,ignore_index=True)
    assert set(g.physical_id)==ids and t.physical_id.is_unique and len(t)==p['n']
    assert set(t.owner_cell)==set(p['cells'])
    for key,mask in [('b',t.layer_b),('c',t.layer_c),('single',t.runs.eq(1)),('amended',t.key_id.lt(0)),('boundary',t.edge)]:
        assert mask.sum()==p[key]
    assert t.status.value_counts().to_dict()==p['states']
    assert t.nfit.max()==p['max_n']
    stats = dict(response=compressed,plain=uncompressed,b_visits=int(t.nfit[t.layer_b].sum()),
                 c_visits=int(t.nfit[t.layer_c].sum()))
    return g,t,stats


def _visits(path,ids,t,p):
    """Read projected native columns first. Use the full schema only in hit row groups."""
    f = pq.ParquetFile(path)
    assert f.metadata.num_rows==p['visits']==t.nfit.sum()
    ids0 = pa.array(list(ids),type=f.schema_arrow.field('physical_id').type)
    scans,exp,nights = set(),set(),set()
    found = []
    # Exact per-partition detection uniqueness, not an approximate count.
    obs = f.read(columns=['detection_id'],use_threads=False).column(0)
    assert not obs.null_count and pc.count_distinct(obs).as_py()==len(obs)
    del obs
    counts = np.zeros(len(t),np.int64)
    index = pd.Index(t.physical_id)
    early = 0
    cols = ['physical_id','group','survey','night','exposure_id']
    for ig in range(f.metadata.num_row_groups):
        have = False
        for block in f.iter_batches(batch_size=131072,row_groups=[ig],columns=cols,use_threads=False):
            vc = pc.value_counts(block.column('physical_id'))
            at = index.get_indexer(vc.field('values').to_pandas())
            assert (at>=0).all()
            counts[at] += vc.field('counts').to_numpy()
            side = pc.equal(block.column('survey'),'SDSS')
            late = pc.invert(side)
            early += pc.sum(side).as_py()
            scans.update(x.rsplit(':',1)[0] for x in pc.unique(pc.filter(block.column('group'),side)).to_pylist())
            exp.update(pc.unique(pc.filter(block.column('exposure_id'),late)).to_pylist())
            nights.update(pc.unique(pc.filter(block.column('night'),late)).to_pylist())
            if not have:
                have = pc.any(pc.is_in(block.column('physical_id'),value_set=ids0)).as_py()
        if have:
            for block in f.iter_batches(batch_size=65536,row_groups=[ig],use_threads=False):
                ok = pc.is_in(block.column('physical_id'),value_set=ids0)
                if pc.any(ok).as_py():
                    found.append(block.filter(ok).to_pandas(use_threads=False))
    np.testing.assert_array_equal(counts,t.nfit.values)
    assert early==p['early']==t.early.sum() and None not in nights
    return pd.concat(found,ignore_index=True),scans,exp,nights


def _audit(key):
    p = CAT.records[key]
    path = _path(key)
    assert STAMPS[key]==_stamp(path)
    batch = key.split('-')[0]
    k = BATCH[batch].get('component',0)
    ids = WANT[key]
    rec = read_summary(verified(path.parent/'read.json',p['input']))
    visit = path.parent/'visits.parquet'
    before = _stamp(visit)
    token = _token(key,ids,p,before,rec)
    cache = CACHE_DIR/(key+'.qa')
    if cache.exists():
        prior = _unpack(cache,token)
        if prior is not None:
            assert _stamp(visit)==before and _stamp(path)==STAMPS[key]
            return prior
    started = time.monotonic()
    g,t,stats = _ground(CAT.bound(key),ids,p,k)
    v,scans,exp,nights = _visits(verified(visit,rec['panel']),ids,t,p)
    assert before==_stamp(visit) and _stamp(path)==STAMPS[key]
    stats['visits_bytes'] = visit.stat().st_size
    extent = (t.ra.ge(355)|t.ra.lt(5)) & t.dec.ge(-90) & t.dec.lt(90)
    assert v.detection_id.is_unique and set(v.physical_id)==ids
    fingerprint = v.groupby('physical_id',sort=False).detection_id.apply(lambda x:hashlib.sha256('\n'.join(x).encode()).hexdigest())
    assert np.array_equal(g.member_sha,fingerprint.reindex(g.physical_id))
    stats['wrap'] = int(extent.sum())
    details = [len(t),p['visits'],len(g),p['amended'],p['boundary'],int(t.status.ne('processed').sum())]
    sky = t.assign(single=t.runs.eq(1),revised=t.key_id.lt(0)).groupby('owner_cell')[
        ['nfit','layer_b','layer_c','revised','single']].sum()
    sky.insert(0,'n',t.owner_cell.value_counts().reindex(sky.index))
    meta = dict(key=key,token=token,details=details,scans=sorted(scans),exposures=sorted(exp,key=str),
                nights=sorted(nights),origins=sorted(t.origin.unique()),stats=stats,
                cells=sky.reset_index().astype('int64').values.tolist(),
                seconds=time.monotonic()-started)
    sign = _pack(cache,meta,g,v)
    return meta,g,v,sign,False


def verified(path,signature):
    if not signature or digest(path)!=signature:
        raise ValueError('changed dependency '+path.name)
    return path


def _token(key,ids,p,before,rec):
    # Top-384 samples may change when more batches are appended. A sample
    # gathered under the previous draw may never silently stand in for it.
    spec = [CODE,key,CAT.meta['batches'][key.split('-')[0]],p['sha256'],p['input'],
            rec['panel'],STAMPS[key],before,sorted(ids)]
    return hashlib.sha256(json.dumps(spec,default=json_default).encode()).hexdigest()


def _pack(dest,meta,g,v):
    # A single private file per completed partition, no pickled payloads.
    # Bind metadata and both Arrow streams before atomically promoting the file.
    raw = []
    for frame in (g,v):
        table = pa.Table.from_pandas(frame,preserve_index=False)
        sink = pa.BufferOutputStream()
        options = pa.ipc.IpcWriteOptions(compression='zstd',use_threads=False)
        with pa.ipc.new_stream(sink,table.schema,options=options) as writer:
            writer.write_table(table)
        raw.append(sink.getvalue())
    header = json.dumps([meta,len(raw[0])],default=json_default,allow_nan=False).encode()+b'\n'
    draft = dest.with_suffix('.writing')
    h = hashlib.sha256()
    with draft.open('wb') as f:
        for block in [header,*raw]:
            f.write(block)
            h.update(block)
        f.write(h.digest())
    draft.replace(dest)
    return h.hexdigest()


def _unpack(path,token):
    packet = path.read_bytes()
    data = memoryview(packet)[:-32]
    h = hashlib.sha256(data)
    if h.digest()!=packet[-32:]:
        print('revalidate damaged audit receipt',path.stem,flush=True)
        return None
    n = packet.index(b'\n')
    meta,width = json.loads(packet[:n])
    if meta['token']!=token:
        return None
    buf = data[n+1:]
    g,v = [pa.ipc.open_stream(b).read_all().to_pandas(use_threads=False) for b in (buf[:width],buf[width:])]
    return meta,g,v,h.hexdigest(),True


def _batch_map(cat):
    out = {}
    parts = {}
    for batch,h in sorted(cat.meta['batches'].items()):
        dest = cat.root/'products'/batch
        rec = read_summary(verified(dest/'complete.json',h))
        assert rec['anchors']==cat.meta['dependency']['anchors'] and rec['parent']==cat.meta['parent']
        k = rec.get('component',0)
        assert k in range(4)
        for key,p in rec['parts'].items():
            assert key.split('-')[0]==batch and key not in parts
            assert p['path']==str(Path('products')/batch/key.split('-')[1]/'catalogue.parquet')
            if batch.startswith('W'):
                assert p['network']==rec['network']
            parts[key] = p
        for label in ('n','visits'):
            assert rec[label]==sum(p[label] for p in rec['parts'].values())
        out[batch] = rec
    assert parts==cat.records
    for col,n in cat.meta['completed'].items():
        if col=='statuses':
            states = Counter()
            for part in parts.values():
                states.update(part['states'])
            assert dict(states)==n
        elif col!='origins':
            assert sum(part[col] for part in parts.values())==n
    return out


def _scan(nproc):
    """Associate every complete partition with its own signed batch and cells."""
    seen = set()
    checks = {}
    sky = defaultdict(lambda:np.zeros(6,np.int64))
    totals = [set(),set(),set()]
    summary = {}
    rec = {}
    wrap = {}
    head = {}
    frames = {}
    stamps = {}
    cached = 0
    with CTX.Pool(nproc,initializer=_init,maxtasksperchild=32) as pool:
        keys = sorted(CAT.records,key=lambda x:-CAT.records[x]['visits'])
        for meta,g,v,h,resumed in pool.imap_unordered(_audit,keys):
            key = meta['key']
            assert key in CAT.records and key not in seen
            assert set(g.physical_id)==set(v.physical_id)==WANT[key]
            batch = key.split('-')[0]
            assert g.component.eq(BATCH[batch].get('component',0)).all()
            assert v.component.eq(BATCH[batch].get('component',0)).all()
            seen.add(key)
            checks[key] = h
            cached += int(resumed)
            rec[key] = meta['details']
            part = summary.setdefault(batch,[set(),set(),set(),set(),Counter()])
            for i,name in enumerate(('scans','exposures','nights','origins')):
                part[i].update(meta[name])
                if i<3:
                    totals[i].update(meta[name])
            part[4].update(meta['stats'])
            for cell,*counts in meta['cells']:
                sky[cell] += np.array(counts,np.int64)
            wrap[key] = meta['stats']['wrap']
            head[key] = g.physical_id.iat[0]
            v['audit_batch'] = batch
            frames[key] = (g,v)
            p = _path(key)
            CAT.checked[p] = STAMPS[key]
            stamps[key] = (_stamp(p.parent/'visits.parquet'),_stamp(p.parent/'read.json'))
            if len(seen)%50==0:
                print('verified',len(seen),len(CAT.records),'resumed',cached,flush=True)
    assert seen==set(CAT.records)
    origins = set().union(*(p[3] for p in summary.values()))
    if 'origins' in CAT.meta['completed']:
        assert len(origins)==CAT.meta['completed']['origins']
    assert sum(a[0] for a in sky.values())==CAT.meta['n']
    skyfile = CAT.root/'public/wideplan.json'
    if 'wideplan' in CAT.meta:
        assert read_summary(skyfile)['plan']==CAT.meta['wideplan']
    if skyfile.is_file():
        expected = {p['owner_cell']:np.array([p[k] for k in ('n','visits','b','c','revised','single')],np.int64)
                    for p in read_summary(skyfile)['sky']}
        assert all(c in expected and (t<=expected[c]).all() for c,t in sky.items())
        if CAT.meta['n']==262680024:
            assert set(sky)==set(expected) and all(np.array_equal(t,expected[c]) for c,t in sky.items())
    batches = {}
    for k in sorted(BATCH):
        x = summary[k]
        token = ''.join(checks[key] for key in sorted(BATCH[k]['parts']))
        batches[k] = dict(scans=len(x[0]),exposures=len(x[1]),nights=len(x[2]),origins=len(x[3]),
                          **x[4],component=BATCH[k].get('component',0),batch_sha256=CAT.meta['batches'][k],
                          audit_sha256=hashlib.sha256(token.encode()).hexdigest())
    g,v = (pd.concat([frames[key][j] for key in sorted(frames)],ignore_index=True) for j in [0,1])
    assert g.physical_id.is_unique and v.detection_id.is_unique
    info = dict(batches=batches,earliest=len(totals[0]),exposures=len(totals[1]),
                nights=len(totals[2]),details={n:rec[n] for n in sorted(rec)},
                resumed=cached,owner_cells=len(sky))
    return g,v,info,wrap,head,stamps


def _subset(source,wanted):
    keys,z,s = source
    assert len(keys)>0 and z.shape==(len(keys),49,2) and s.shape==(len(keys),4)
    j = np.minimum(len(keys)-1,np.searchsorted(keys,wanted))
    hit = keys[j]==wanted
    i = j[hit]
    return wanted[hit],z[i],s[i]


def _nodes(name):
    rec = BATCH[name]
    k = rec.get('component',0)
    dest = CAT.root/'products'/name
    if not rec['network']:
        return name,None
    m = read_summary(verified(dest/f'component_{k}.json',rec['network']))
    grid = [np.load(verified(dest/f'private_{k}_{field}.npy',sig),mmap_mode='r')
            for field,sig in zip(('keys','nodes','support'),m['sha']+[m['support']])]
    assert len(grid[0])==rec['knots']['cold']+rec['knots']['overlap']
    assert np.all(grid[0][1:]>grid[0][:-1])
    return name,_subset(grid,NEEDS[name] if name.startswith('W') else INITIAL)


def _networks(v,nproc,r,grid):
    """Keep only probe knots. W batches can reuse the baseline, never a sibling."""
    global NEEDS, INITIAL
    NEEDS = {}
    inputs = defaultdict(list)
    for name,f in v.groupby('audit_batch'):
        k = BATCH[name].get('component',0)
        co = f.ra_deg.values,f.dec_deg.values,f.gi0.to_numpy(int)
        NEEDS[name] = np.unique(np.concatenate([q for q,_ in grid.corners(*co)]))
        inputs[k].append(NEEDS[name])
    assert set(NEEDS)==set(BATCH)
    initial = [a for name,a in NEEDS.items() if not name.startswith('W')]
    INITIAL = np.unique(np.concatenate(initial)) if initial else np.array([],dtype=np.int64)
    state = {}
    hot = {}
    shared = Counter()
    def load(k,chunk):
        keys,z,s,done = state[k]
        row,a,b = chunk
        i = np.searchsorted(keys,row)
        assert np.array_equal(keys[i],row)
        overlap = done[i]
        if overlap.any():
            shared[k] += int(overlap.sum())
            np.testing.assert_allclose(z[i[overlap]],a[overlap],rtol=1.e-5,atol=1.e-5)
            np.testing.assert_allclose(s[i[overlap]],b[overlap],rtol=1.e-7,atol=1.e-6)
        z[i],s[i],done[i] = a,b,True
    for k,items in inputs.items():
        keys = np.unique(np.concatenate(items))
        state[k] = (keys,np.empty((len(keys),49,2),'f4'),np.empty((len(keys),4)),np.zeros(len(keys),bool))
        if k in r.CACHE:
            load(k,_subset(r.CACHE[k],keys))
        hot[k] = state[k][-1].copy()
    with CTX.Pool(nproc,initializer=_init) as pool:
        for name,chunk in pool.imap(_nodes,sorted(BATCH)):
            k = BATCH[name].get('component',0)
            if chunk is not None:
                load(k,chunk)
            ix = np.searchsorted(state[k][0],NEEDS[name])
            if name.startswith('W'):
                cold = NEEDS[name][~hot[k][ix]]
                assert not len(cold) or (chunk is not None and np.isin(cold,chunk[0]).all())
            assert state[k][-1][ix].all()
    for k,(keys,z,s,done) in state.items():
        assert done.all()
        r.CACHE[k] = (keys,z,s)
    return {str(k):dict(knots=len(keys),shared=shared[k],hot=int(hot[k].sum()))
            for k,(keys,*_) in state.items()}


def _queries(wrap,head):
    # Test the actual query API on an RA seam and each physical component.
    # The full-sky seam denominator was accumulated in the streamed pass.
    def size(key):
        return CAT.records[key]['bytes']
    keys = {min((k for k in CAT.records if BATCH[k.split('-')[0]].get('component',0)==j),key=size)
            for j in {m.get('component',0) for m in BATCH.values()}}
    if sum(wrap.values()):
        keys.add(min((k for k,z in wrap.items() if z),key=size))
    wanted = [head[k] for k in sorted(keys)]
    got = CAT.query(physical_id=wanted+['not-in-scope-227'],partitions=sorted(keys),columns=['ra','epoch'])
    assert got.status.iat[-1]=='outside_selection' and got.epoch.iloc[:-1].eq(2015.5).all()
    actual = CAT.query(bounds=(355,5,-90,90),partitions=sorted(keys),columns=['ra'])
    assert len(actual)==sum(wrap[k] for k in keys)
    assert (actual.ra.ge(355)|actual.ra.lt(5)).all()
    # Corrupt a disposable private copy only, then recover the same digest.
    with tempfile.TemporaryDirectory(dir=os.environ['TMPDIR']) as tmp:
        tmp = Path(tmp)
        for name in ('release.json','release.sha256'):
            shutil.copy(CAT.root/name,tmp/name)
        test = Catalogue(tmp/'release.json')
        key = min(keys,key=size)
        found = tmp/CAT.records[key]['path']
        found.parent.mkdir(parents=True)
        shutil.copy(CAT.bound(key),found)
        assert test.bound(key)==found.resolve()
        with found.open('ab') as f:
            f.write(b'!')
        try:
            test.bound(key)
        except ValueError:
            pass
        else:
            raise ValueError('accepted changed partition')
        shutil.copy(CAT.bound(key),found)
        assert test.bound(key)==found.resolve()
    return dict(checked=len(keys),wrap_rows=len(actual),wrap_all=sum(wrap.values()))


def _original(g,v,entry):
    from .catalogue_v223 import Catalogue as Parent
    from .accept_members_v223 import visits
    with Parent(entry) as old:
        u = g.groupby(['component',g.key_id.lt(0)],sort=False).head(2).copy()
        u.status = 'finite'
        chk = visits(old,old.details(u[['physical_id','origin','key_id','component','status']]))
        raw = v.set_index('detection_id').loc[chk.detection_id]
        for field in 'physical_id ra_deg dec_deg observation_time sigma_east_mas sigma_north_mas'.split():
            np.testing.assert_array_equal(chk[field].values,raw[field].values)
    return len(chk)


def validate():
    from .count_v227 import B,U,W,guard,write,read
    from .produce_v227 import r,grid,check_match
    global CAT,BATCH,STAMPS,WANT,CACHE_DIR,CODE
    guard()
    _init()
    start = time.monotonic()
    CODE = digest(Path(__file__))
    nproc = max(1,min(32,int(os.environ['NCPU'])-2))
    CAT = Catalogue(U/'release.json')
    assert CAT.meta['parent']==digest(U/'public/parent.json')
    assert CAT.meta['dependency']==read('v227_plan')
    BATCH = _batch_map(CAT)
    CACHE_DIR = U/'wide/audit'
    CACHE_DIR.mkdir(mode=0o700,parents=True,exist_ok=True)
    print('start',CAT.signature,CAT.meta['n'],len(BATCH),len(CAT.records),nproc,flush=True)
    selected,counts,WANT,STAMPS,collisions,lineage = _choose(B,nproc)
    assert len(selected)>0
    print('selected',len(selected),time.monotonic()-start,flush=True)
    g,v,info,wrap,head,stamps = _scan(nproc)
    print('readback',len(g),len(v),time.monotonic()-start,flush=True)
    query = _queries(wrap,head)
    lookup = CAT.meta['lookup']
    assert lookup['order']==sorted(CAT.records) and lookup['n']==CAT.meta['n']
    assert sum(row[2] for row in lookup['physical'].values())==lookup['n']
    for path,tag,count in lookup['physical'].values():
        assert verified(CAT.root/path,tag).stat().st_size==count*8
    query['index_buckets']=len(lookup['physical'])
    r.base()
    networks = _networks(v,nproc,r,grid)
    del v['audit_batch']
    print('networks',networks,time.monotonic()-start,flush=True)
    replay,_,d,l = sample(v,read('v226_error')['law'],nproc)
    assert len(replay)==len(g) and replay.physical_id.is_unique
    check_match(replay,g)
    delta = {}
    for k in ['cov','response','parts','photo']:
        x = np.stack(replay[k])
        y = np.stack(g.set_index('physical_id').loc[replay.physical_id,k])
        np.testing.assert_allclose(x,y,atol=1e-5 if k=='response' else 1e-6,rtol=1e-5 if k=='response' else 1e-7)
        delta[k] = np.max(abs(x-y))
    raw = _original(g,v,W/'release.json')
    valid = report(replay,d,l,selected)
    check = dict(**info,high_error=int((g.ve+g.vn>200).sum()),split_count=len(d),joint_max=float(d.joint_delta.max()),
                 fallback=int(g.status.ne('processed').sum()),revised=int(g.key_id.lt(0).sum()),signature=CAT.signature,
                 n=CAT.meta['n'],counts=counts,probe=len(replay),visits=len(v),delta=delta,
                 knots=sum(s['knots'] for s in networks.values()),networks=networks,split=valid,
                 negative=True,raw=raw,queries=query,hash_collisions=collisions,lineage=lineage,code=CODE)
    assert Catalogue(U/'release.json').signature==CAT.signature and digest(Path(__file__))==CODE
    for key,path_stamp in STAMPS.items():
        path = _path(key)
        assert _stamp(path)==path_stamp
        assert stamps[key]==(_stamp(path.parent/'visits.parquet'),_stamp(path.parent/'read.json'))
    write('audit',check)
    print('pass',CAT.meta['n'],len(replay),delta,time.monotonic()-start,flush=True)


if __name__=='__main__':
    validate()
