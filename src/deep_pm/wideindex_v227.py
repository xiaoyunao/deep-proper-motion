"""Preassign the A remainder. Production IDs and all intermediate data remain private."""
from .count_v227 import *
from .catalogue_v227 import Catalogue as Product
from .catalogue_v223 import verified
from .io import digest,save_json
from collections import Counter
import math,sys,json
WIDE=U/'wide'
def ticket(m):
    return hashlib.sha256(json.dumps(m,sort_keys=True).encode()).hexdigest()
def index():
    guard()
    cat=Product(U/'release.json')
    WIDE.mkdir(exist_ok=True)
    release=WIDE/'roster.json'
    if release.exists():
        print('existing',digest(release));return
    anchor=read_summary(OUT/'parent.json')
    assert cat.meta['parent']==digest(OUT/'parent.json')
    assert len(cat.meta['batches'])>=5
    covered=[j for p in cat.records.values() for j in p['cells']]
    assert covered==anchor['order'][:len(covered)]
    with Catalogue(W/'release.json') as old:
        files=old.fileset
        hashes=[q['sha'] for q in old.meta['partitions']]
    with ThreadPoolExecutor(10) as workers:
        assert list(workers.map(digest,files))==hashes
    print('verified input',len(covered),cat.meta['n'],flush=True)
    db=duckdb.connect(config={'threads':32,'memory_limit':'151GB','preserve_insertion_order':False,
                              'max_temp_directory_size':'24GiB','temp_directory':os.environ['TMPDIR']})
    db.read_parquet([str(t) for t in files]).create_view('original')
    db.read_parquet([str(cat.bound(k)) for k in cat.records]).create_view('first')
    db.execute("create table done as select physical_id,owner_cell from first")
    # Anti-join exactly the published identities, including any objects crossing an edge.
    assert db.sql('select count(distinct physical_id) from done').fetchone()[0]==cat.meta['n']
    db.sql(f"""create view a as select {','.join(cols)},{cell} as owner_cell from original where primary_sample""")
    db.execute("""create table todo as select a.* from a anti join done using(physical_id)""")
    assert db.sql("select count(*) from todo where owner_cell in ("+','.join(map(str,covered))+")").fetchone()[0]==0
    assert db.sql("select count(*) from todo").fetchone()[0]+cat.meta['n']==262680024
    assert db.sql('select count(*) from todo where owner_cell is null or component is null').fetchone()[0]==0
    geo=db.sql("""select owner_cell,count(*) n,sum(nfit) visits,count_if(passes=127) b,
        count_if(passes=127 and r>=21 and r<23) c,count_if(key_id<0) revised,count_if(sdss_runs=1) single
        from (select owner_cell,nfit,passes,r,key_id,sdss_runs from todo union all
              select owner_cell,nfit,passes,r,key_id,sdss_runs from first) group by 1 order by 1""").df()
    assert geo.n.sum()==262680024 and geo.b.sum()==73920227 and geo.c.sum()==23542832
    print('coverage',len(geo),flush=True)
    orig=db.sql("""select component,origin,mode(owner_cell) loc,count(*) n,sum(nfit) m
        from todo group by 1,2""").df()
    # Sort adjacent origins by local sky strip. Largest blocks are deliberately assigned alone if necessary.
    orig['x']=orig['loc']%360
    orig['y']=orig['loc']//360
    orig['strip']=orig.y//4
    orig=orig.sort_values(['component','strip','x','y','origin']).reset_index(drop=True)
    ids=[];sizes=Counter();j=-1;prev=-1;v=n=0
    for row in orig.itertuples():
        k=int(row.component)
        if k!=prev or v+row.m>24500000 or n+row.n>1600000 or sizes[j]>=195:
            j+=1;v=n=0
        ids.append(j);sizes[j]+=1;prev=k;v+=row.m;n+=row.n
    orig['wid']=ids
    db.register('sequence',orig[['component','origin','wid']])
    db.read_parquet(str(verified(A/'private_roles.parquet',read('v224_roles')['hashes'][1]))).create_view('roles')
    db.execute('set partitioned_write_max_open_files=330')
    # Deterministic within-batch sort is applied on read, never rely on file order.
    shard=WIDE/'parts'
    shard.mkdir(exist_ok=True)
    db.execute(f"""copy (select q.*,coalesce(v.spec,false) spec,coalesce(v.role,'other') historical_role,h.wid
      from todo q join sequence h using(origin,component) left join roles v using(physical_id))
      to '{shard}' (format parquet,partition_by(wid),compression zstd,overwrite_or_ignore,row_group_size 65536)""")
    meta={}
    def check(g):
        i,t=g
        path=shard/f'wid={i}/data_0.parquet'
        paths=sorted(path.parent.glob('*.parquet'))
        import pyarrow.parquet as pq
        assert paths and sum(pq.ParquetFile(p).metadata.num_rows for p in paths)==int(t.n.sum())
        return f'W{i:04d}',dict(k=int(t.component.iat[0]),n=int(t.n.sum()),visits=int(t.m.sum()),
                  origins=len(t),max_origin=int(t.m.max()),inputs={str(p.relative_to(WIDE)):digest(p) for p in paths})
    with ThreadPoolExecutor(8) as pool:meta.update(pool.map(check,orig.groupby('wid')))
    assert sum(i['n'] for i in meta.values())+cat.meta['n']==262680024
    info=dict(signed=cat.signature,control=cat.meta['parent'],remaining=meta,version=digest(Path(__file__)))
    save_json(WIDE/'roster.new',info);(WIDE/'roster.new').replace(release)
    (WIDE/'roster.sha256').write_text(digest(release)+'\n')
    write('wideplan',dict(prior=cat.signature,cut=len(covered),plan=digest(release),
        remaining={k:{a:b for a,b in t.items() if a!='inputs'} for k,t in meta.items()},sky=geo.to_dict('records')))
    print('done',len(meta),orig.m.max(),flush=True)
if __name__=='__main__':index()
