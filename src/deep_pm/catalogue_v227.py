"""Read only the signed v2.27 T product. No fall-through to J or the research panel."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from .catalogue_v226 import sha, skybox


def _stamp(path):
    stat = path.stat()
    return (stat.st_dev,stat.st_ino,stat.st_size,stat.st_mtime_ns,stat.st_ctime_ns)


def candidates(a):
    """Morphological control, not stellar truth. Spectroscopic exclusions are separate."""
    return (a.sd6.eq(True) & a.star.ge(.8) & a.pointlike.eq(True) & a.reference_used.eq(False)
            & a.competition.eq(False) & a.held.eq(False) & a.holdout_reference.eq(False)).fillna(False)


class Catalogue:
    """Snapshot the signed entry. Query the actual T position, never the parent position."""
    def __init__(self,entry):
        p = Path(entry).resolve()
        self.root = p.parent
        self.signature = sha(p)
        self.meta = json.loads(p.read_bytes())
        if self.signature != p.with_suffix('.sha256').read_text().strip() or self.signature != sha(p):
            raise ValueError('entry signature mismatch')
        if self.meta['version'] != 'v2.27' or not self.meta['parts']:
            raise ValueError('wrong release or empty footprint')
        self.checked = {}
        self.records = self.meta['parts']
        paths = [str((self.root/s['path']).resolve()) for s in self.records.values()]
        if len(set(paths)) != len(paths):
            raise ValueError('duplicate partitions')

    def bound(self,part):
        s = self.records[str(part)]
        p = (self.root/s['path']).resolve()
        p.relative_to(self.root)
        stamp = _stamp(p)
        if self.checked.get(p) != stamp:
            if sha(p) != s['sha256'] or stamp != _stamp(p):
                raise ValueError('changed partition '+str(part))
            if pq.ParquetFile(p).metadata.num_rows != int(s['n']):
                raise ValueError('partition count mismatch')
            self.checked[p] = stamp
        return p

    def iter_parts(self, physical_id=None, bounds=None, layer='A', quality=None, columns=None,
                   partitions=None, batch_size=16384):
        """Stream DataFrames. columns=None includes cov and response. quality is a boolean callable."""
        if layer not in ('A','B','C'):
            raise ValueError('layer must be A, B or C')
        if quality is not None and not callable(quality):
            raise TypeError('pass a predicate over dataframe columns')
        take = [] if physical_id is None else np.atleast_1d(physical_id).tolist()
        requested = None if columns is None else list(dict.fromkeys(['physical_id','status','partition',*columns]))
        readcols = None
        if requested is not None and quality is None:
            readcols = sorted(set(requested + ['E','N','pmra','pmdec','ra','dec','layer_b','layer_c'])
                              - {'partition','epoch','pmra_error','pmdec_error','error_version','weight_version','zero_applied'})
            if 'pmra_error' in requested or 'pmdec_error' in requested:
                readcols = sorted(set(readcols+['ve','vn']))
        hit = None
        if 'lookup' in self.meta and (physical_id is not None or bounds is not None):
            from .lookup_v227 import select
            hit = select(self.root,self.meta['lookup'],None if physical_id is None else take,bounds)
        for part in (sorted(self.records) if partitions is None else dict.fromkeys(map(str,partitions))):
            if hit is not None and part not in hit:
                continue
            path = self.bound(part)
            stream = pq.ParquetFile(path)
            for batch in stream.iter_batches(batch_size=batch_size,columns=readcols,use_threads=False):
                a = batch.to_pandas(use_threads=False)
                if physical_id is not None:
                    a = a[a.physical_id.isin(take)]
                if bounds is not None:
                    a = a[skybox(a,bounds)]
                if layer != 'A':
                    a = a[a['layer_'+layer.lower()].eq(True)]
                if not len(a):
                    continue
                ok = a.status.isin(['processed','partial','no_local'])
                left = a.loc[ok,['pmra','pmdec']].to_numpy(dtype=float)
                right = a.loc[ok,['E','N']].to_numpy(dtype=float)
                if not np.isfinite(left).all() or not np.array_equal(left,right):
                    raise ValueError('invalid ground motion')
                if not a.physical_id.is_unique:
                    raise ValueError('duplicate source')
                a = a.copy()
                a['partition'],a['epoch'] = part,2015.5
                a['weight_version'],a['error_version'],a['zero_applied'] = 'W0','repeat',False
                if {'ve','vn'} <= set(a):
                    a['pmra_error'],a['pmdec_error'] = np.sqrt(a.ve),np.sqrt(a.vn)
                if quality is not None:
                    a = a.loc[quality(a)]
                if _stamp(path) != self.checked[path]:
                    raise ValueError('partition changed while reading')
                if len(a):
                    yield a if requested is None else a[requested]

    def query(self,physical_id=None,bounds=None,**kwargs):
        """For bounded queries. For large regions, consume iter_parts() instead."""
        if physical_id is None and bounds is None and kwargs.get('partitions') is None:
            raise ValueError('supply physical_id, bounds, or partitions')
        chunks = list(self.iter_parts(physical_id,bounds,**kwargs))
        a = pd.concat(chunks,ignore_index=True) if chunks else pd.DataFrame(columns=['physical_id','status'])
        if not a.physical_id.is_unique:
            raise ValueError('ambiguous cross-partition identity')
        if physical_id is not None:
            ids = list(dict.fromkeys(np.atleast_1d(physical_id).tolist()))
            filtered = (bounds is not None or kwargs.get('quality') is not None or
                        kwargs.get('layer','A') != 'A' or kwargs.get('partitions') is not None)
            a = a.set_index('physical_id').reindex(ids).reset_index()
            a['status'] = a.status.fillna('outside_selection' if filtered else 'not_processed')
        return a


def _basis(ra,dec):
    a,b = np.deg2rad([np.atleast_1d(ra),np.atleast_1d(dec)])
    return np.stack((np.c_[np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)],
                     np.c_[-np.sin(a),np.cos(a),np.zeros_like(a)],
                     np.c_[-np.cos(a)*np.sin(b),-np.sin(a)*np.sin(b),np.cos(b)]),axis=1)


def transport(ra,dec,center):
    """Map each local east/north vector to the centre by its short great circle."""
    a = _basis(ra,dec)
    b = _basis(*center)[0]
    den = 1+a[:,0]@b[0]
    if np.any(den < 1.e-8):
        raise ValueError('no unique local transport at antipode')
    par = (a[:,1:]@b[0])[:,:,None]*(a[:,0]+b[0])[:,None,:]/den[:,None,None]
    return ((a[:,1:]-par)@b[1:].T).transpose(0,2,1)


def group(rows,weights,center=None):
    """Signed weights are supplied as is. center=None reproduces historical component averages."""
    a = rows.reset_index(drop=True)
    w = np.asarray(weights,float)
    if w.shape != (len(a),) or not np.isfinite(w).all() or a.physical_id.isna().any():
        raise ValueError('invalid identity or weights')
    if not a.physical_id.is_unique:
        w = pd.Series(w).groupby(a.physical_id,sort=False).sum().to_numpy()
        # Only duplicate views of the same signed fit can be combined.
        dup = a[a.physical_id.duplicated(keep=False)]
        for _,q in dup.groupby('physical_id'):
            for col in ('ra','dec','component','E','N','cov','response'):
                if any(not np.array_equal(q[col].iat[0],v) for v in q[col].iloc[1:]):
                    raise ValueError('conflicting duplicate source')
        a = a.drop_duplicates('physical_id')
    if not len(a) or a.component.isna().any() or a.component.nunique()!=1:
        raise ValueError('require one physical network; do not join independent reference draws')
    m = a[['E','N']].to_numpy(float)
    c = np.stack(a['cov']).astype(float).reshape(-1,4,4)[:,1::2,1::2]
    d = np.stack(a.response).astype(float).reshape(-1,48,4)[:,:,1::2]
    if not (np.isfinite(c).all() and np.isfinite(m).all() and np.isfinite(d).all()):
        raise ValueError('missing fit or covariance')
    if center is not None:
        r = transport(a.ra.values,a.dec.values,center)
        m = np.einsum('nij,nj->ni',r,m)
        c = r@c@r.transpose(0,2,1)
        d = d@r.transpose(0,2,1)
    d -= d.mean(axis=1,keepdims=True)
    ref = d.transpose(0,2,1)@d/47
    ind = np.einsum('i,ijk->jk',w*w,c-ref)
    delta = np.einsum('n,ndi->di',w,d)
    shared = delta.T@delta/47
    naive = np.einsum('i,ijk->jk',w*w,c)
    return dict(n=len(a),motion=w@m,weight=w.sum(),independent=ind,shared=shared,full=ind+shared,
                naive_se=np.sqrt(np.diag(naive)),se=np.sqrt(np.diag(ind+shared)))
