"""Frozen sample of signed fields, v2.29. Extract by labels only, no PM cuts."""
from fields_pilot import *
import pyarrow.compute as pc
from deep_pm.widescore_v227 import _roles
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
PUB=HERE.parent/'public'

def panel():
    assert __debug__ and os.environ.get('SLURM_JOB_ID')
    os.umask(0o077)
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    HERE.mkdir(exist_ok=True);PUB.mkdir(exist_ok=True)
    t=time.monotonic()
    cat=Catalogue(ROOT/'v2.27/release.json')
    parts=partitions(cat)
    dst=HERE/'panel.parquet'
    stamp=dst.with_suffix('.json')
    if stamp.exists():
        s=json.loads(stamp.read_bytes())
        assert s['release']==PIN and s['sha256']==sha(dst) and s['parts']==parts
        return
    labels,files=_roles(ROOT)
    assert labels.index.is_unique
    print('labels',len(labels),time.monotonic()-t,flush=True)
    def part(k):
        pf=pq.ParquetFile(cat.bound(k))
        z=[]
        for w in pf.iter_batches(columns=PCOLS+['historical_role'],batch_size=16384,use_threads=False):
            u=pc.or_(pc.fill_null(w.column(w.schema.get_field_index('spec')),False),
                     pc.fill_null(pc.equal(w.column(w.schema.get_field_index('historical_role')),'galaxy'),False))
            rb=w.filter(u)
            if rb.num_rows:z.append(rb)
        if not z:return
        a=pa.Table.from_batches(z).to_pandas(use_threads=False)
        pos=labels.index.get_indexer(a.physical_id)
        assert (pos>=0).all()
        for col in 'role reserve trained confirmed seen25 seen26'.split():
            a[col]=labels[col].to_numpy()[pos]
        assert np.array_equal(a.role,a.historical_role)
        assert np.array_equal(a.spec,labels.spec.to_numpy()[pos])
        for col in 'held spec pointlike competition reference_used'.split():
            a[col]=a[col].fillna(col in ('competition','reference_used')).astype(bool)
        a['partition']=k
        keep=~(a.competition|a.reference_used|a.trained|a.reserve)
        a['old']=a.seen25|a.seen26
        a['clean_spec']=a.spec&keep&a.role.isin(['test','control','galaxy','dev'])
        a['fresh_point']=a.clean_spec&a.role.eq('test')&~a.old&a.pointlike
        a['control_point']=a.clean_spec&a.role.eq('control')&~a.old&a.pointlike
        a['strict']=keep&a.role.eq('galaxy')&~a.spec&~a.old
        a=a[a.spec|a.strict].reset_index(drop=True)
        if not len(a):return
        d=np.stack(a.pop('response')).reshape(-1,48,4)[:,:,1::2].astype('float64').ravel()
        tb=pa.Table.from_pandas(a,preserve_index=False)
        return tb.append_column('rep',pa.FixedSizeListArray.from_arrays(pa.array(d),96))

    counts=Counter();sub=[];ids=[]
    temp=HERE/('panel-'+os.environ['SLURM_JOB_ID']+'.tmp')
    writer=None
    try:
        with ThreadPoolExecutor(max_workers=5) as pool:
            for i,tb in enumerate(pool.map(part,parts),1):
                if tb is None:continue
                if writer is None:
                    schema=tb.schema
                    writer=pq.ParquetWriter(temp,schema,compression='snappy',use_dictionary=False)
                writer.write_table(tb.cast(schema))
                f=tb.select(['physical_id','strict','held','fresh_point','control_point','spec','passes','r']).to_pandas(use_threads=False)
                ids.extend(f.physical_id)
                counts.update({c:int(f[c].sum()) for c in 'strict fresh_point control_point spec'.split()})
                counts['strict_held']+=int((f.strict&f.held).sum())
                sub.append(f.loc[f.strict,['r','passes']])
                if i%40==0:print('fields input',i,dict(counts),time.monotonic()-t,flush=True)
    finally:
        if writer is not None:writer.close()
    assert pd.Index(ids).is_unique and len(ids)==pq.ParquetFile(temp).metadata.num_rows
    g=pd.concat(sub,ignore_index=True)
    noB=(g.passes.astype('int64')&123)==123
    B=g.passes==127
    names=['lt21','21','22','23','other']
    names_id=np.select([g.r<21,g.r<22,g.r<23,g.r<23.5],names[:4],default='other')
    box=pd.DataFrame([dict(bin=s,parent=int(z.sum()),B=int((B&z).sum()),
                           without_star=int((noB&z).sum()),extra=int((noB&~B&z).sum()))
                      for s in names for z in [names_id==s]])
    box.to_csv(PUB/'06_galaxy_selection.csv',index=False)
    temp.replace(dst)
    s=dict(release=PIN,parts=parts,nA=sum(cat.records[k]['n'] for k in parts),
           roles=files,n=len(ids),sha256=sha(dst),counts=dict(counts))
    stamp.write_text(json.dumps(s,default=str))
    print('fields panel',dict(counts),box.to_dict('records'),time.monotonic()-t,
          resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
if __name__=='__main__':panel()
