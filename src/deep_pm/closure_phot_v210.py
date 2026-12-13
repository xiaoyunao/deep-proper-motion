"""Use signed physical galaxy membership, archived colour and real exposure times."""
import os
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import duckdb
import pandas as pd
import numpy as np
from .reference_visits_v26 import optional_input
from .io import read_summary,save_json,digest
from .alias_closure_v25 import literal
from .closure_sample_v210 import BASE

def colours(task):
    f,entries=task
    result=[]
    for core,g in f.groupby('source_core'):
        e=entries[core]
        folder=Path(e['source'])
        if digest(folder/'run_manifest.json')!=e['source_receipt_sha256']:
            raise ValueError('Invalid receipt')
        try:
            ok=optional_input(folder,'sdss.csv')
        except ValueError:
            ok=False
        if not ok:
            from .chromatic_visits_v29 import SDSS
            from .sdss_colour_cov_v26 import measured_colours
            v=g.join(measured_colours(g.detection_id,SDSS),on='detection_id')
            v=v[v.gi.between(-1,4)&v.ri.between(-1,2.5)]
            print('FITS fallback',core,len(g),len(v),flush=True)
            result.append(v[['rid','gi']])
            continue
        x=pd.read_csv(folder/'sdss.csv',usecols=lambda c:c.lower() in {'objid','psfmag_g','psfmag_i','psfmag_r'},dtype=str)
        x.columns=x.columns.str.lower()
        if len(x.columns)!=4:
            continue
        x=x.rename(columns=dict(objid='detection_id'))
        x.detection_id='SDSS:'+x.detection_id
        v=g.merge(x.drop_duplicates(),on='detection_id',validate='many_to_one')
        a=v[['psfmag_g','psfmag_r','psfmag_i']].apply(pd.to_numeric,errors='coerce').to_numpy()
        v['gi']=np.where(((a>10)&(a<35)).all(1),a[:,0]-a[:,2],np.nan)
        v['ri']=a[:,1]-a[:,2]
        v=v[v.gi.between(-1,4)&v.ri.between(-1,2.5)]
        result.append(v[['rid','gi']])
    return pd.concat(result,ignore_index=True) if result else pd.DataFrame(columns=['rid','gi'])

def extract(task):
    part,w,signature=task
    p=w/'raw'/f'{part}.parquet'
    dest=w/'col'/p.name
    rec=dest.with_suffix('.json')
    if rec.is_file() and read_summary(rec)['signature'] in [signature,signature[:2]+['7a5af6b3238efa233be8da51938e228aa5e9114b411f8763f1248ca16bb5bd50']] and read_summary(rec)['sha']==digest(dest):
        return
    z=colours((pd.read_parquet(w/'raw'/('part='+str(part))),REG))
    z.to_parquet(dest,index=False)
    save_json(rec,dict(signature=signature,sha=digest(dest)))

def run(b):
    global REG
    root=b/'v2.10'
    old=b/'v2.7/main-production'
    assert digest(b/'v2.9/release.json')==BASE
    plan=b/'v2.4/joint/registration/private_full_coordinate_plan.json'
    REG={e['core']:e for e in read_summary(plan)['cores']}
    out=root/'active'
    out.mkdir(exist_ok=True)
    with duckdb.connect() as db:
        db.execute("SET threads=36")
        db.execute("SET memory_limit='180GB'")
        db.execute("SET temp_directory=?",[os.environ["TMPDIR"]])
        visits=b/'v2.6/visits'
        if not (out/'exposures.json').exists():
            files=sorted(visits.glob('*.parquet'))
            db.read_parquet(list(map(str,files))).create_view('v')
            print('schema',db.sql('describe v').fetchall(),flush=True)
            x=db.sql("""SELECT "group",min(instrument) AS instrument,min(band) AS band,
              min(observation_time) AS tt,max(observation_time)-min(observation_time) AS dt,
              count(distinct instrument||band) AS n FROM v WHERE survey='NSC' AND time_scale='TT'
              GROUP BY 1""").fetchdf()
            x.to_parquet(out/'times.parquet',index=False)
            save_json(out/'exposures.json',dict(sources=len(files),ng=len(x),sha=digest(out/'times.parquet')))
            print('NSC',len(x),x.dt.describe(),flush=True)
        for k,c in enumerate(read_summary(old/'adopted_reference.json')['components']):
            folder=b/c['folder']
            graph=folder.parent.parent/'graph/reference.duckdb'
            w=out/str(k)
            (w/'raw').mkdir(exist_ok=True,parents=True)
            (w/'col').mkdir(exist_ok=True)
            sig=[digest(plan),digest(folder/'private_numeric_binding.json'),digest(Path(__file__))]
            batches=512 if k==0 else 1
            if not (w/'phot.json').exists():
                db.execute(f"ATTACH {literal(graph)} AS g (READ_ONLY)")
                db.read_parquet(str(folder/'private_reference_index.parquet')).create_view('idx',replace=True)
                print(k,'intake',flush=True)
                db.execute(f"""CREATE OR REPLACE TEMP TABLE candidates AS SELECT rid,source_core,detection_id,
                  ra_deg,dec_deg,hash(source_core)%{batches} AS part FROM g.active JOIN idx USING(reference)
                  WHERE starts_with("group",'SDSS:')""")
                print('active early',db.sql('select count(*) from candidates').fetchone(),flush=True)
                db.execute("DETACH g")
                parts=db.sql("select distinct part from candidates").fetchnumpy()['part'].tolist()
                db.execute(f"""COPY (SELECT * FROM candidates) TO {literal(w/'raw')} (FORMAT PARQUET,
                  PARTITION_BY(part),OVERWRITE_OR_IGNORE,COMPRESSION ZSTD)""")
                db.execute('drop table candidates')
                save_json(w/'phot.json',dict(parts=parts,signature=sig))
            info=read_summary(w/'phot.json')
            assert info['signature'] in [sig,sig[:2]+['7a5af6b3238efa233be8da51938e228aa5e9114b411f8763f1248ca16bb5bd50']]
            with ProcessPoolExecutor(max_workers=48 if k==0 else 1) as pool:
                for i,_ in enumerate(pool.map(extract,[(p,w,sig) for p in info['parts']])):
                    if i%40==0: print('colour batch',i,flush=True)
            dest=w/'sources.parquet'
            db.execute(f"""COPY (WITH sky AS (SELECT rid,first(ra_deg order by detection_id) AS ra,
               first(dec_deg order by detection_id) AS dec FROM read_parquet({literal(w/'raw'/'part=*'/'*.parquet')}) GROUP BY 1),
               colour AS (SELECT rid,median(gi) AS gi FROM read_parquet({literal(w/'col'/'*.parquet')}) GROUP BY 1)
               SELECT * FROM sky LEFT JOIN colour USING(rid) ORDER BY rid) TO {literal(dest)} (FORMAT PARQUET)""")
            n,m=db.sql(f"SELECT count(*),count(gi) FROM read_parquet({literal(dest)})").fetchone()
            print('photometric support',k,n,m,flush=True)
            save_json(w/'sources.json',dict(sources=n,usable=m,sha=digest(dest),input=digest(w/'phot.json')))

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
