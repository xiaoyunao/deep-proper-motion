"""One sparse state overlay, without discovering, merging or dropping any sources."""
import os,sys,traceback
from itertools import zip_longest
from concurrent.futures import ProcessPoolExecutor,as_completed
from multiprocessing import get_context
from pathlib import Path
from time import monotonic
from hashlib import sha256
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import duckdb
from .closure_scope_v210 import read_scope
from .chromatic_visits_v29 import native
from .production_targets_v27 import context,DETECTION_COLUMNS
from .unified_fit_v212 import batch
from .io import digest,save_json,read_summary

def setup(b):
    global CTX,ROOT,REG,OWN,SIGN
    # Randomly ordered members in a partition otherwise reopen the same SDSS
    # fields on every batch. Bound the per-worker cache and preserve all rows.
    from functools import lru_cache
    from . import sdss_colour_cov_v26 as phot
    phot.field_colours=lru_cache(maxsize=160)(phot.field_colours.__wrapped__)
    ROOT=b/'v2.12/production'
    REG={e['core']:e for e in read_summary(b/'v2.4/joint/registration/private_full_coordinate_plan.json')['cores']}
    OWN=read_summary(ROOT/'private_owners.json')
    sign=read_summary(ROOT/'reference.json')
    assert sign['adoption']==digest(b/'v2.12/adoption.json')
    assert read_summary(b/'v2.12/adoption.json')['lock']==digest(b/'v2.12/lock.json')
    model=read_summary(b/'v2.12/lock.json')['model']
    groups,prev,ver,_=context(b)
    assert sign['parent']==ver
    models=[]
    for k,m in enumerate(prev):
        path=ROOT/'reference'/f'component-{k:04d}'/'adopted.npz'
        h=digest(path)
        assert h==sign['components'][k]['sha']
        with np.load(path) as a:
            np.testing.assert_array_equal(a['names'],m[1].to_numpy())
            models.append((m[0],m[1],a['position'],a['draws'],None,h))
    geo=read_scope(b)
    CTX=groups,models,model,geo,prev
    SIGN=[digest(ROOT/'reference.json'),digest(ROOT/'private_owners.json'),digest(Path(__file__).with_name('unified_fit_v212.py')),
          digest(Path(__file__).with_name('unified_model_v212.py'))]
    (ROOT/'delta').mkdir(exist_ok=True)

def tracks(name):
    b=ROOT.parent.parent
    entry=REG[name]
    path=b/'v2.7/main-production/origins'/(name+'.parquet')
    sha=read_summary(path.with_suffix('.json'))[path.name]
    if digest(path)!=sha:raise ValueError('changed origin')
    a=ROOT/'owners'/path.name
    assert digest(a)==OWN['origins'][name][1]
    owners=pd.read_parquet(a,use_threads=False)
    assert owners.physical_id.is_unique
    tab=pd.read_parquet(path,columns=['physical_id','fit_ids','r','magnitude_error_median','pm_e','pm_n','reference_model_sha'],
                         filters=[('status','=','finite')],use_threads=False)
    tab=tab.merge(owners,on='physical_id',how='inner',validate='one_to_one')
    if not len(tab):return tab,None,sha
    ids=set(i for block in tab.fit_ids for i in block)
    if sum(map(len,tab.fit_ids))!=len(ids):raise ValueError('member duplicated')
    raw=native(Path(entry['source']),entry,ids,indexed=True)
    if len(raw)!=len(ids) or not raw.detection_id.is_unique:raise ValueError('missing member')
    return tab,raw.set_index('detection_id'),sha

def scan_photometry(ids):
    """Group SDSS identifiers before opening photoObj, with restartable narrow receipts."""
    from .sdss_colour_cov_v26 import measured_colours
    from .chromatic_visits_v29 import SDSS
    folder=ROOT/'motion_photometry'
    key=sha256(('\n'.join(ids)).encode()).hexdigest()
    table=folder/(key+'.parquet')
    note=table.with_suffix('.json')
    bind=[OWN['motion'],digest(Path(__file__).with_name('sdss_colour_cov_v26.py')),key]
    if note.is_file():
        ticket=read_summary(note)
        assert ticket['inputs']==bind and digest(table)==ticket['sha']
    else:
        cols=measured_colours(ids,SDSS)
        cols.reset_index().to_parquet(table,index=False)
        save_json(note,dict(inputs=bind,sha=digest(table)))
    return table

def motion_colours(x,workers):
    ids=sorted(x.index[x.survey.eq('SDSS')].tolist())
    if not ids:return x
    (ROOT/'motion_photometry').mkdir(exist_ok=True)
    parts=[ids[i:i+640] for i in range(0,len(ids),640)]
    print('SDSS photometry',len(ids),len(parts),flush=True)
    with ProcessPoolExecutor(workers,mp_context=get_context('fork')) as pool:
        tables=[]
        for i,path in enumerate(pool.map(scan_photometry,parts)):
            tables.append(pd.read_parquet(path,use_threads=False))
            if i%100==0:print('colour ranges',i,flush=True)
    cols=pd.concat(tables,ignore_index=True).set_index('detection_id')
    assert cols.index.is_unique
    return x.join(cols[['gi','var_gi']].astype(float))

def load_motion(b):
    p=ROOT/'private_motion.parquet'
    assert OWN['motion']==digest(p)
    a=pd.read_parquet(p)
    with duckdb.connect() as db:
        db.execute('set threads=32')
        db.execute("set memory_limit='180GB'")
        db.register('motion',a)
        db.execute('create temp table wanted as select unnest(fit_ids) as detection_id from motion')
        paths=[str(arc/'native/*.parquet') for arc in (b/'v2.8/adoption',b/'v2.9/adopted/v2.8/adoption')]
        db.read_parquet(paths,union_by_name=True).create_view('v')
        cols=','.join('v.'+k for k in DETECTION_COLUMNS)
        raw=db.sql(f'''select distinct on (detection_id) {cols},v.origin from v semi join wanted using(detection_id)
                       order by detection_id,v.origin''').df()
    assert sum(map(len,a.fit_ids))==len(raw)
    from .unified_trial_v27 import raw_errors
    s=raw[['sigma_east_mas','sigma_north_mas']].isna().any(axis=1)
    for name,g in raw[s].groupby('origin'):
        x=g.copy()
        raw_errors(x,Path(REG[name]['source']))
        raw.loc[x.index,['sigma_east_mas','sigma_north_mas']]=x[['sigma_east_mas','sigma_north_mas']]
    return a,raw.set_index('detection_id'),OWN['motion']

def subset(pair):
    lo,hi=pair
    z,p=batch(BLOCK.iloc[lo:hi],VISITS,CTX)
    z=z.merge(BLOCK.iloc[lo:hi][['physical_id','reference_used','holdout_reference']],on='physical_id',validate='one_to_one')
    assert len(z)==hi-lo
    return z,p

def part(name,workers=1):
    global BLOCK,VISITS
    t=monotonic()
    p=ROOT/'delta'/(name+'.parquet')
    marker=p.with_suffix('.json')
    if marker.exists():
        row=read_summary(marker)
        if row['sign']!=SIGN or (row['n'] and digest(p)!=row['sha']):raise ValueError('version conflict')
        return name,row['n'],0.
    if name=='motion':
        BLOCK,VISITS,parent=load_motion(ROOT.parent.parent)
        VISITS=motion_colours(VISITS,workers)
        workers=min(workers,32)
    else:
        BLOCK,VISITS,parent=tracks(name)
        if len(BLOCK) and OWN['origins'][name][2]<4.e9:
            # Scan each SDSS field once, not once per 1,600-source slice.
            from .sdss_colour_cov_v26 import measured_colours
            from .chromatic_visits_v29 import SDSS
            ids=VISITS.index[VISITS.survey.eq('SDSS')]
            phot=measured_colours(ids,SDSS)[['gi','var_gi']].astype(float)
            assert phot.index.is_unique
            VISITS=VISITS.join(phot)
    n=len(BLOCK)
    res=dict(sign=SIGN,parent=parent,n=n,io_seconds=monotonic()-t,job=os.environ['SLURM_JOB_ID'])
    res['loader']=[digest(Path(__file__).with_name(f+'.py')) for f in
                   ['unified_sources_v212','sdss_colour_cov_v26','chromatic_visits_v29']]
    if n:
        assert VISITS.index.is_unique
        chunk=max(6,min(1600,int(n*40000/len(VISITS))))
        pairs=[(i,min(i+chunk,n)) for i in range(0,n,chunk)]
        tmp=p.with_suffix('.partial')
        peak=0.
        stabilized=0
        writer=None
        pool=ProcessPoolExecutor(workers,mp_context=get_context('fork')) if workers>1 else None
        try:
            for z,parity in (pool.map(subset,pairs) if pool else map(subset,pairs)):
                peak=max(peak,parity)
                stabilized+=int(z.cov_roundoff.sum())
                table=pa.Table.from_pandas(z,preserve_index=False)
                if writer is None:
                    schema=table.schema
                    schema=schema.set(schema.get_field_index('reduced_mahalanobis'),pa.field('reduced_mahalanobis',pa.float64()))
                    writer=pq.ParquetWriter(tmp,schema,compression='zstd')
                writer.write_table(table.cast(schema))
        finally:
            if pool:pool.shutdown()
            if writer:writer.close()
        assert pq.ParquetFile(tmp).metadata.num_rows==n
        tmp.replace(p)
        res.update(sha=digest(p),stabilized=stabilized,parity=peak,rows=len(VISITS),size=p.stat().st_size)
    BLOCK=VISITS=None
    res['seconds']=monotonic()-t
    save_json(marker,res)
    return name,n,res['seconds']

def release_memory():
    global BLOCK,VISITS
    BLOCK=VISITS=None
    import gc,ctypes
    gc.collect()
    pa.default_memory_pool().release_unused()
    if sys.platform=='linux':
        ctypes.CDLL(None).malloc_trim(0)

def monitored(name,workers=1):
    try:
        return part(name,workers)
    except Exception:
        print('retained for retry',name,traceback.format_exc(),flush=True)
        return None
    finally:
        release_memory()

def run(b,mode,partno='0',parts='1',workers='56',*reserved):
    setup(b)
    workers=int(workers)
    entries=sorted(OWN['origins'],key=lambda n:(-OWN['origins'][n][2],n))
    if mode=='single':
        assert partno in entries
        if not (ROOT/'delta'/(partno+'.json')).exists():
            print(part(partno,workers),flush=True)
        return
    if mode=='probe':
        name=partno
        lo=pq.ParquetFile(ROOT/'delta'/(name+'.partial')).metadata.num_rows
        block,visits,_=tracks(name)
        chunk=max(6,min(1600,int(len(block)*40000/len(visits))))
        print('first incomplete range',lo,lo+chunk,len(block),flush=True)
        batch(block.iloc[lo:lo+chunk],visits,CTX)
        return
    if mode=='motion':
        print(part('motion',workers),flush=True)
        return
    if mode in ('retry','tail'):
        names=list(reserved)
        assert names and len(names)==len(set(names)) and set(names)<=set(entries)
        reserved=[]
    elif mode=='pilot':
        names=entries[12::max(1,len(entries)//96)][:96]
    else:
        limits={'huge':(4.e9,np.inf),'dense':(1.e9,4.e9),'normal':(0,1.e9)}
        lo,hi=limits[mode]
        names=[n for n in entries if lo<=OWN['origins'][n][2]<hi][int(partno)::int(parts)]
    if reserved:names=[n for n in names if n not in reserved]
    names=[n for n in names if not (ROOT/'delta'/(n+'.json')).exists()]
    if mode in ('normal','dense'):
        # Mix size bands to keep the heaviest readers out of the same wave.
        waves=min(5,max(1,len(names)//(2*workers)))
        names=[str(s) for row in zip_longest(*np.array_split(names,waves)) for s in row if s is not None]
    print('scheduled',mode,len(names),flush=True)
    errors=0
    if mode in ('huge','tail'):
        for n in names:
            r=monitored(n,workers)
            if r is None:errors+=1
            else:print(r,flush=True)
    else:
        with ProcessPoolExecutor(workers,mp_context=get_context('fork')) as pool:
            for i,x in enumerate(as_completed([pool.submit(monitored,n) for n in names])):
                r=x.result()
                if r is None:
                    errors+=1
                    continue
                if i%25==0 or r[-1]>180:print('partition',i,r,flush=True)

    if errors:raise RuntimeError(('unsigned origins',errors))

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion',*sys.argv[1:])
