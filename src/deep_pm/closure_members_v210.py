"""Reconstruct SDSS exclusions with the two original DR17 native flag words."""
import os
from pathlib import Path
import pandas as pd
import duckdb
from .io import digest,read_summary,save_json
from .production_targets_v27 import context
from .alias_closure_v25 import literal

SQL="""
WITH src AS (SELECT physical_id,ids,native_flag_words FROM s SEMI JOIN zone USING(physical_id)),
items AS (SELECT physical_id,unnest(ids) AS id,unnest(native_flag_words) AS flags FROM src),
sd AS (SELECT physical_id,CASE WHEN len(string_split(id,':'))=5
      THEN split_part(id,':',2)||':'||split_part(id,':',3) ELSE
      (((split_part(id,':',2)::UBIGINT >> 32) & 65535)::varchar||':'||
      ((split_part(id,':',2)::UBIGINT >> 29) & 7)::varchar) END AS grp,
      try_cast('0x'||split_part(flags,':',1) AS BIGINT) a,
      try_cast('0x'||split_part(flags,':',2) AS BIGINT) b FROM items WHERE starts_with(id,'SDSS:')),
words AS (SELECT *,((a & 262148)=0 AND NOT ((a & 4096)>0 AND (b & 4096)>0)) ok FROM sd),
cases AS (SELECT physical_id, CASE WHEN bool_or(ok AND calibrated.grp IS NOT NULL) THEN 'other_input_or_membership'
                WHEN bool_or(ok) THEN 'no_calibrated_clean_group'
                WHEN bool_or(ok IS NULL) THEN 'unknown_flags' ELSE 'all_native_bad' END why
                FROM words LEFT JOIN calibrated USING(grp) GROUP BY physical_id)
SELECT mag, q IS NOT NULL AS strict_faint,coalesce(why,'no_attached_scan') cause,
       count(*) AS n,sum(phot_only_r_count>0) AS photo FROM zone LEFT JOIN cases USING(physical_id)
       LEFT JOIN q USING(physical_id) GROUP BY ALL
""".replace('sum(phot_only_r_count>0)','sum((phot_only_r_count>0)::int)')

def run(b):
    w=b/'v2.10'
    scope=w/'scope'
    prod=b/'v2.7/main-production'
    base=b/'v2.9/adopted/v2.8/adoption'
    groups,_,ref,_=context(b)
    entries=read_summary(b/'v2.4/joint/registration/private_full_coordinate_plan.json')['cores']
    note=read_summary(scope/'scope.json')
    root=w/'members'
    root.mkdir(exist_ok=True)
    sig=[digest(scope/'scope.json'),ref,digest(Path(__file__))]
    with duckdb.connect() as db:
        db.execute("SET threads=40")
        db.execute("SET memory_limit='200GB'")
        db.execute("SET temp_directory=?",[os.environ['TMPDIR']])
        db.register('calibrated',pd.DataFrame({'grp':[g[5:] for g in groups if g.startswith('SDSS:')]}))
        db.register('entries',pd.DataFrame({'origin':[e['core'] for e in entries]}))
        db.read_parquet(str(base/'science/private_spectra.parquet')).create_view('spec')
        db.execute("""CREATE TEMP TABLE q AS SELECT external AS physical_id,q FROM spec WHERE valid AND r>=23
            AND r<23.5 AND isfinite(xiao_pm_e+xiao_pm_n+nsc_pm_e+nsc_pm_n)""")
        db.execute(f"ATTACH {literal(base/'amendments.duckdb')} AS changes (READ_ONLY)")
        rows=[]
        for i in range(33):
            receipt=root/f'{i}.json'
            if receipt.exists() and read_summary(receipt)['signature']==sig:
                rows+=read_summary(receipt)['rows']
                continue
            file=scope/f'{i}.parquet'
            assert digest(file)==note['parts'][file.name]
            db.execute(f"""CREATE OR REPLACE TEMP TABLE zone AS SELECT physical_id,phot_only_r_count,
                CASE WHEN r IS NULL THEN 'unknown' WHEN r<21 THEN 'bright' WHEN r<22 THEN '21'
                WHEN r<23 THEN '22' ELSE '23' END AS mag FROM read_parquet({literal(file)})
                WHERE mode='nsc_only' AND zone=3""")
            if i==32:
                db.execute('CREATE OR REPLACE TEMP VIEW s AS SELECT * FROM changes.additions')
            else:
                ps=[str(prod/'origins'/(k+'.parquet')) for k, in db.sql(f'SELECT origin FROM entries WHERE hash(origin)%32={i}').fetchall()]
                db.read_parquet(ps).create_view('s',replace=True)
            r=db.sql(SQL).fetchdf().to_dict('records')
            rows+=r
            save_json(receipt,dict(signature=sig,rows=r))
            print('traced',i,flush=True)
    tab=pd.DataFrame(rows).groupby(['mag','strict_faint','cause']).sum().reset_index()
    assert tab.n.sum()==sum(x['n'] for x in note['rows'] if x['zone']==3 and x['mode']=='nsc_only')
    save_json(w/'exclusions.json',dict(signature=sig,rows=tab.to_dict('records')))
if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
