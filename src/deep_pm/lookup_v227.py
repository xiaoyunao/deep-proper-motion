"""Signed sparse index of actual T sky cells and 48-bit ID prefixes.

Prefix collisions deliberately retain every possible partition. Only a match
of the full physical identity in the signed catalogue may return a source.
"""
import hashlib
import re
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pyarrow.parquet as pq
from .catalogue_v226 import sha


def create(root, records, workers=12):
    root=Path(root)
    names=sorted(records)
    assert 0<len(names)<65536
    n=sum(r["n"] for r in records.values())
    keys=np.empty(n,dtype='<u8')
    starts=np.cumsum([0]+[records[i]['n'] for i in names])
    def read(i):
        r=records[names[i]]
        path=root/r["path"]
        f=pq.ParquetFile(path)
        q=f.read(columns=['physical_id','actual_cell','ra','dec'],use_threads=False)
        assert len(q)==r["n"]
        sky=np.floor(q['ra'].to_numpy()%360).astype(int)+360*np.minimum(119,
            np.floor(60*(1+np.sin(np.radians(q['dec'].to_numpy())))).astype(int))
        assert np.array_equal(sky,q['actual_cell'].to_numpy())
        ids=q['physical_id'].to_pylist()
        assert all(len(x)==64 for x in ids)
        v=bytes.fromhex(''.join(ids))
        assert len(v)==len(ids)*32
        a=keys[starts[i]:starts[i+1]]
        a[:]=np.frombuffer(v,dtype='>u8')[::4]
        a &= np.uint64(0xffffffffffff0000)
        a |= np.uint64(i)
        return np.unique(sky).tolist()
    with ThreadPoolExecutor(workers) as pool:
        spatial=dict(zip(names,pool.map(read,range(len(names)))))
    keys.sort()
    storage=root/'lookup'
    storage.mkdir(exist_ok=True)
    parts={}
    for i in range(256):
        hi=len(keys) if i==255 else int(keys.searchsorted(np.uint64((i+1)<<56)))
        lo=int(keys.searchsorted(np.uint64(i<<56)))
        if lo==hi:continue
        data=keys[lo:hi].tobytes()
        tag=hashlib.sha256(data).hexdigest()
        path=storage/(f'{i:02x}-'+tag+'.u64')
        if not path.exists() or sha(path)!=tag:
            tmp=path.with_suffix('.writing')
            tmp.write_bytes(data)
            tmp.replace(path)
        assert sha(path)==tag
        parts[f'{i:02x}']=[str(path.relative_to(root)),tag,hi-lo]
    assert sum(x[2] for x in parts.values())==n
    return dict(version=1,physical=parts,sky=spatial,n=n,order=names)


def select(root,index,take,bounds):
    names=index["order"]
    live=set(names)
    if take is not None:
        hits=set()
        buckets={}
        for s in take:
            if isinstance(s,str) and re.fullmatch('[a-f0-9]{64}',s):
                buckets.setdefault(s[:2],set()).add(int(s[:12],16))
        for b,values in buckets.items():
            if b not in index["physical"]:continue
            p,tag,count=index["physical"][b]
            path=(root/p).resolve()
            path.relative_to(root)
            raw=path.read_bytes()
            if hashlib.sha256(raw).hexdigest()!=tag or len(raw)!=8*count:
                raise ValueError('index checksum failed')
            keys=np.frombuffer(raw,dtype='<u8')
            values=np.array(list(values),dtype='uint64')<<np.uint64(16)
            lo=keys.searchsorted(values)
            hi=keys.searchsorted(values | np.uint64(65535),side='right')
            for start,stop in zip(lo,hi):
                hits.update(names[int(x)&65535] for x in keys[start:stop])
        live &= hits
    if bounds is not None:
        l,h,s,n=map(float,bounds)
        if not (0<=l<=360 and 0<=h<=360 and l!=h and -90<=s<n<=90):
            raise ValueError('Use two distinct longitudes and increasing declination')
        # Include one row of padding against rounding at polar/row boundaries.
        a,b=60*(1+np.sin(np.radians([s,n])))
        def overlaps(i):
            x=i%360
            return a-2<=i//360<=b+1 and ((x+1>l and x<h) if l<h else (x+1>l or x<h))
        live={p for p in live if any(overlaps(i) for i in index["sky"][p])}
    return live
