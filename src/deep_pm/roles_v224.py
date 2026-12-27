"""Frozen inputs and disjoint physical roles. No PM readout at this stage."""
import os,time
from pathlib import Path
import duckdb
import pandas as pd
import numpy as np
import healpy as hp
from scipy.spatial import cKDTree
from .physics_v224 import xyz
from .io import digest,read_summary,save_json

def db224():
    db=duckdb.connect()
    n=int(os.environ['NCPU'])
    db.execute(f"set threads={n}; set memory_limit='{int(2.1*n)}GB'; set preserve_insertion_order=false; set max_temp_directory_size='10GiB'")
    db.execute('set temp_directory=?',[os.environ['TMPDIR']])
    return db

def put(db,d,name,sql,sig):
    p=d/f'private_{name}.parquet'
    r=p.with_suffix('.json')
    if not r.exists():
        tmp=p.with_suffix('.tmp'+os.environ['SLURM_JOB_ID'])
        assert not p.exists()
        db.execute(f"copy ({sql}) to '{tmp}' (format parquet, compression zstd)")
        tmp.replace(p)
        save_json(r,dict(inputs=sig,sha=digest(p)))
    m=read_summary(r)
    assert m['inputs']==sig and digest(p)==m['sha']
    print('sealed',name,p.stat().st_size,flush=True)
    db.read_parquet(str(p)).create_view('v_'+name)
    return m['sha']

def run(b,d):
    w=b/'v2.23'
    plan=Path('results/summary/v224_plan.json')
    assert __debug__ and digest(w/'release.json')==read_summary(plan)['release']
    names=dict(q=w/'private_quality_frozen.parquet',cl=w/'private_cluster_check.parquet',
          ext=w/'private_external_j.parquet',gp=d/'private_gaia.parquet',dv=d/'private_dev.parquet')
    sig={k:digest(v) for k,v in names.items()}
    sig.update(plan=digest(plan),release=digest(w/'release.json'))
    assert sig['q']==read_summary(w/'quality_join.json')['sha']
    start=time.monotonic()
    with db224() as db:
        q=db.sql
        for k,p in names.items():db.read_parquet(str(p)).create_view(k)
        db.read_parquet([str(w/'index'/f'{i:02}.parquet') for i in range(33)]).create_view('ix')
        db.execute("""create temp table targets as select distinct physical_id from (
        select physical_id from ext union all select physical_id from cl union all select physical_id from gp);
        create temp table wanted as select physical_id,spec,coalesce(confirmed,false) confirmed,
        coalesce(trained,false) trained,draw from q union all
        select physical_id,false,false,false,hash(physical_id,223) from targets anti join q using(physical_id)""")
        idx=put(db,d,'index','select i.*, w.* exclude(physical_id) from ix i inner join wanted w using(physical_id)',sig)
        checks=q("""select count(*), count(distinct physical_id), count(*) filter(where bad or
         (high_quality is distinct from (primary_sample and passes=127)) or (confirmed and trained)),
         (select count(*) from wanted), (select count(*) from q anti join v_index using(physical_id)),
         (select count(*) from cl anti join v_index using(physical_id)),(select count(*) from gp anti join v_index using(physical_id)) from v_index""").fetchone()
        print('projection',checks,time.monotonic()-start,flush=True)
        assert checks[0]==checks[1] and checks[2]==checks[4]==checks[5]==0
        cs=put(db,d,'candidates',"""select physical_id,r,cam,pointlike,obs_gi,ra_deg,dec_deg,run,night,origin,span_years
          from ix where high_quality and hash(physical_id,224)%512=0""",dict(plan=sig['plan'],release=sig['release']))
        # Exact spherical buffers, batched to keep the RAM bound. No outcome columns.
        sky=pd.read_parquet(names['gp'])
        tr=cKDTree(xyz(sky.ra_deg,sky.dec_deg))
        center=xyz(211.3637,28.5344)
        cat=[]
        import pyarrow as pa
        for batch in db.execute("select physical_id,ra_deg,dec_deg from v_index where primary_sample and status='finite'").fetch_record_batch(400000):
            ra,dec=[batch.column(k).to_numpy() for k in (1,2)]
            x=xyz(ra,dec)
            pix=hp.ang2pix(32,ra,dec,lonlat=True)
            folds=(((hp.pix2ang(32,pix,lonlat=True)[0]+36)%360)//72).astype('int8')
            reserved=(np.linalg.norm(x-center,axis=1)<=2*np.sin(np.deg2rad(1))) | (
                tr.query(x,distance_upper_bound=2*np.sin(np.deg2rad(.5)))[1]<tr.n)
            cat.append(pa.table(dict(physical_id=batch.column(0),fold=folds,nearby=reserved,pix=pix.astype('int32'))))
        db.register('foot',pa.concat_tables(cat))
        sql="""with x as (select i.physical_id,i.ra_deg,i.dec_deg,i.spec,i.held,
            i.draw%10 as h,i.confirmed,i.trained,i.reference_used,i.competition,f.fold,f.pix,
            f.nearby or i.origin in (select origin from gp) as reserve,
            t.physical_id is not null as stellar, v.physical_id is not null as old_dev,
            i.held and i.holdout_reference and i.reference_count=1 as single_held
            from v_index i inner join foot f using(physical_id)
            left join targets t using(physical_id) left join (select distinct physical_id from dv) v using(physical_id))
            select *,case when stellar or coalesce(competition,true) or trained or coalesce(reference_used,true)
                or (spec and held) then 'excluded'
              when old_dev and not reserve then 'dev'
              when old_dev then 'excluded'
              when spec and confirmed and not reserve then 'test'
              when spec and not confirmed and h between 3 and 8 then 'control'
              when not spec and single_held and h in (8,9) then 'galaxy'
              when reserve then 'excluded'
              when spec and not confirmed and h<3 or (not spec and single_held) then 'dev'
              when spec and not confirmed and h=9 then 'test' else 'excluded' end as role from x"""
        role=put(db,d,'roles',sql,dict(inputs=sig,idx=idx,rule='v1'))
        counts=q("""select role,spec,confirmed,reserve,fold,count(*),count(distinct pix)
            from v_roles group by all order by all""").fetchall()
        assert q("""select count(*)=count(distinct physical_id) and count(*) filter(where role in ('test','control','galaxy')
        and (stellar or old_dev or reference_used or trained or competition))=0 from v_roles""").fetchone()[0]
        pre=q("""select role,floor(i.r),high_quality,count(*),count(distinct pix),count(distinct run),count(distinct night),
             count(distinct origin),count(*) filter(where pointlike) from v_roles a join v_index i using(physical_id)
             where i.r>=21 and i.r<23 and role in ('dev','control','test') and a.spec group by all order by all""").fetchall()
        half=[[r,m,flag,1.96*1.2533*(4.29 if m==21 else 6.68)/np.sqrt(n)] for r,m,flag,n,*_ in pre if r=='test']
        print('before score',pre,flush=True)
        save_json(d/'public/roles.json',dict(projection=checks,hashes=[idx,role,cs],roster=counts,design=pre,
              iid95half=half,sample=q('select count(*) from v_candidates').fetchone()[0],seconds=time.monotonic()-start))
if __name__=='__main__':
    b=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    run(b,b/'v2.24')
