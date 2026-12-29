"""Verify the station-night discrepancy in sealed T metadata. No new fits."""
import os, json
from pathlib import Path
from collections import Counter
from multiprocessing import get_context

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute
import pyarrow.parquet as pq

from .catalogue_v227 import Catalogue, _stamp
from .count_v227 import U,guard,write
from .unified_selection_v27 import observing_night
from .io import digest,read_summary

def one(name):
    path = CAT.bound(name)
    cols = 'physical_id nights nsc_nights layer_b layer_c status key_id'.split()
    a=pq.ParquetFile(path).read(columns=cols,use_threads=False).to_pandas(use_threads=False)
    by=Counter()
    for k,mask in [('A',a.layer_b.notna()),('B',a.layer_b),('C',a.layer_c)]:
        by.update({k+'_'+key:int(n) for key,n in a.status[mask].value_counts().items()})
    diff = a[a.nights!=a.nsc_nights].set_index('physical_id')
    if not len(diff):return by
    by['changed']=len(diff)
    by['amended']=int(diff.key_id.lt(0).sum())
    by['increased']=int(diff.nights.gt(diff.nsc_nights).sum())
    by['parent_zero']=int(diff.nsc_nights.eq(0).sum())
    p=path.parent/'visits.parquet'
    token=_stamp(p)
    receipt=p.parent/'read.json'
    assert digest(receipt)==CAT.records[name]['input'] and digest(p)==read_summary(receipt)['panel']
    raw=pq.ParquetFile(p)
    cols='physical_id survey observation_time instrument exposure_id night'.split()
    selected=[]
    for i in range(raw.metadata.num_row_groups):
        x=raw.read_row_group(i,columns=cols,use_threads=False)
        m=pa.compute.is_in(x.column('physical_id'),value_set=pa.array(diff.index.tolist(),type=x.schema.field('physical_id').type))
        if pa.compute.any(m).as_py():
            selected.append(x.filter(m).to_pandas(use_threads=False))
    assert token==_stamp(p)
    v=pd.concat(selected,ignore_index=True)
    v=v[v.survey.ne('SDSS')].reset_index(drop=True)
    by['late']=len(v)
    a=observing_night(v)
    b=a.copy()
    z=a.isna()
    by['unset']=int(z.sum())
    if z.any():
        fix=v[z].copy()
        fix['instrument']=fix.exposure_id.str.extract('(?i)(c4d|k4m|ksb)',expand=False)
        b.loc[z]=observing_night(fix)
    by['unresolved']=int(b.isna().sum())
    by['label_disagreements']=int((b.fillna('missing')!=v.night.fillna('missing')).sum())
    for label,series in [('unfilled',a),('reconstructed',b),('stored',v.night)]:
        n=series.groupby(v.physical_id).nunique().reindex(diff.index)
        assert n.notna().all()
        for field in ['nsc_nights','nights']:
            by[label+'_matches_'+field]=int(n.eq(diff[field]).sum())
    return by

if __name__=='__main__':
    guard()
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    CAT=Catalogue(U/'release.json')
    expected=read_summary(U/'public/score.json')
    assert expected['release']==CAT.signature
    total=Counter()
    with get_context('fork').Pool(min(int(os.environ['NCPU'])-2,24)) as pool:
        for i,r in enumerate(pool.imap_unordered(one,CAT.records)):
            total.update(r)
            if (i+1)%300==0:print('read',i+1,total['changed'],flush=True)
    assert total['changed']==expected['vs_parent']['nights']
    assert Catalogue(U/'release.json').signature==CAT.signature
    for layer,k in zip('ABC',['n','b','c']):
        assert sum(total[layer+'_'+name] for name in ('processed','partial','no_local'))==CAT.meta['completed'][k]
    print('verified',dict(total),flush=True)
    write('nights',dict(release=CAT.signature,**total))
