"""Per-owner equality and covariance closure with bound narrow readout."""
from pathlib import Path
import os,sys
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
import numpy as np
import pandas as pd
import duckdb
from .io import digest,read_summary,save_json
from .unified_model_v212 import clean
from .alias_closure_v25 import literal
from .unified_release_v212 import BASE

FINITE=518647598
PARENT=902921192

def checked_file(p):
    m=read_summary(p)
    if m['n'] and digest(p.with_suffix('.parquet'))!=m['sha']:raise ValueError('state SHA')
    return p.stem,m

def summary(b):
    w=b/'v2.12';root=w/'production'
    own=read_summary(root/'private_owners.json')
    expected=set(own['origins'])|{'motion'}
    with ThreadPoolExecutor(18) as pool:
        meta=dict(pool.map(checked_file,(root/'delta').glob('*.json')))
    done=expected&set(meta)
    rows=sum(meta[n]['n'] for n in done)
    counts=Counter()
    for n in done:
        m=meta[n]
        counts[m['job']]+=m['n']
    cost=dict(origins=len(done),missing=len(expected-done),rows=rows,by_job=counts,
              max_parity=max([a.get('parity',0) for a in meta.values()]+[0]),
              bytes=sum(m.get('size',0) for m in meta.values()),
              remaining_gb=sum(own['origins'][n][2] for n in expected-done if n!='motion')/1.e9)
    print(cost,flush=True)
    if expected!=set(meta):
        save_json(root/'progress.json',cost)
        return False
    assert rows==FINITE and meta['motion']['n']==258785
    hashes={tuple(m['sign']) for m in meta.values()}
    # The only kernel change handles *failed* float64 Cholesky calls;
    # all prior successes follow the identical arithmetic path.
    old='fe13204cdddaa38365704ab90244bffdf631a22f1bfc66fdf8ef9da5a7ad17ee'
    current=digest(Path(__file__).with_name('unified_fit_v212.py'))
    assert {s[2] for s in hashes}<={old,current}
    assert all(s[:2]==hashes_key[:2] and s[3:]==hashes_key[3:] for s in hashes for hashes_key in hashes)
    assert meta['motion']['sign'][3]==digest(Path(__file__).with_name('unified_model_v212.py'))
    cost['kernels']={k:sum(m['n'] for m in meta.values() if m['sign'][2]==k) for k in [old,current]}
    cost['stabilized']=sum(m.get('stabilized',0) for m in meta.values())
    cost['receipts']={k:sum(m.get(k,0) for m in meta.values()) for k in ['rows','seconds','io_seconds']}
    assert meta['motion']['sign'][:2]==[digest(root/'reference.json'),digest(root/'private_owners.json')]
    assert digest(b/'v2.11/release.json')==BASE
    save_json(root/'cost.json',cost)
    save_json(root/'private_state_manifest.json',dict(signatures=sorted(hashes),kernels={n:m['sign'][2] for n,m in meta.items()},files={n+'.parquet':m['sha'] for n,m in sorted(meta.items()) if m['n']}))
    return True

def audit(b):
    w=b/'v2.12'
    src=w/'production'
    if not summary(b):raise ValueError('Incomplete source set')
    geo=b/'v2.10/scope'
    original=read_summary(geo/'scope.json')
    assert digest(geo/'scope.json')==read_summary(b/'v2.10/release.json')['scope']
    sample=b/'v2.9/adopted/v2.8/adoption/science/private_spectra.parquet'
    assert digest(sample)==read_summary(b/'v2.11/pairs.json')['spectra']
    manifest=src/'private_state_manifest.json'
    files=read_summary(manifest)['files']
    dest=src/'readout'
    dest.mkdir(exist_ok=True)
    parts=[]
    tags=['sdss_var','nsc_var','floor_var','shared_reference_var','direct_coefficient_var','photometric_var','reference_coefficient_cross']
    names=[s.removesuffix('_var') if hasattr(s,'removesuffix') else s[:-4] if s.endswith('_var') else s for s in tags]
    with duckdb.connect() as db:
        db.execute("SET threads=42")
        db.execute("SET memory_limit='260GB'")
        db.execute('SET preserve_insertion_order=false')
        db.execute('SET temp_directory=?',[os.environ['TMPDIR']])
        stars=read_summary(b/'v2.11/external_inputs.json')
        db.read_parquet(str(sample)).create_view('spectra')
        db.read_parquet([str(b/'v2.11'/('private_'+n+'.parquet')) for n in stars],union_by_name=True).create_view('stars')
        db.execute("""create temp table requested as select external physical_id from spectra where valid
                      union select ground_id from stars where matched""")
        db.register('registered',pd.DataFrame({'name':[n[:-8] for n in files if n!='motion.parquet']}))
        for k in range(33):
            target=dest/f'{k}.parquet'
            ticket=target.with_suffix('.json')
            sig=[digest(manifest),digest(Path(__file__)),digest(geo/'scope.json')]
            if ticket.exists():
                q=read_summary(ticket)
                assert q['signature']==sig and q['sha']==digest(target)
                parts.append(q)
                continue
            old=geo/target.name
            assert digest(old)==original['parts'][old.name]
            paths=['motion'] if k==32 else [x for x, in db.sql(f'select name from registered where hash(name)%32={k}').fetchall()]
            db.read_parquet([str(src/'delta'/(p+'.parquet')) for p in paths],union_by_name=True).create_view('updates',replace=True)
            db.read_parquet(str(old)).create_view('old_scope',replace=True)
            totals=db.sql("""select count(*),count(distinct physical_id),sum((status='finite')::bigint) from old_scope""").fetchone()
            assert totals[0]==totals[1]
            count=db.sql('select count(*), count(distinct physical_id) from updates').fetchone()
            assert count[0]==count[1]==totals[2],(k,count,totals)
            # Closure is exact by equality to unique signed parent bucket, not just total count.
            ratios=','.join(f'{tag}[{a}]/cov4[{h}] as {n}_{a}' for a,h in [(1,6),(2,16)] for tag,n in zip(tags,names))
            db.execute(f"""create or replace temp table selected as select d.physical_id, d.ra_deg as ra,d.dec_deg as "dec",
              pm_e,pm_n,dominant_group,s.mode,s.r,scan_zone as zone,s.zone as old_zone,s.sdss_runs,s.nsc_nights,
              s.span_years,s.nsc_member,component,pointlike,colour_support,mag_support,n_core,n_k,n_l,n_m,obs_gi,
              sqrt(cov4[6]) as se_e,sqrt(cov4[16]) as se_n,s.held is not null as held,reference_used,
              {ratios} from updates d join old_scope s using(physical_id) where s.status='finite'""")
            closure=' or '.join(['abs('+'+'.join(n+'_'+a for n in names)+'-1)>0.00001' for a in ['1','2']])
            n,bad,swap=db.sql(f"""select count(*),count(*) filter(where ({closure}) or
               not isfinite(pm_e+pm_n+se_e+se_n+ra+"dec") or se_e<=0 or se_n<=0 or (held and reference_used)
               or n_k>n_core or n_m>n_core or n_l>n_core or component not between 0 and 3),
               sum((zone<>old_zone)::bigint) from selected""").fetchone()
            assert n==count[0] and not bad,(n,bad,count)
            tab=db.sql("""select mode,zone,component,case when r is null then -1 else floor(r)::int end mag,
              count(*) as n,sum(pointlike::bigint) as points,sum((n_k>0)::bigint) as direct_k,sum((n_l>0)::bigint) as direct_l,
              sum((n_m>0)::bigint) as direct_m,sum((n_core>0)::bigint) as eligible_band,sum((n_k<n_core)::bigint) as incomplete_k,
              sum(n_core) as core_visits,sum(n_k) as k_visits,sum(n_l) as l_visits,sum(n_m) as m_visits,
              sum(reference_used::bigint) as training,sum(held::bigint) as held
              from selected group by all""").df()
            db.execute(f"""copy (select s.*, r.physical_id is not null as requested from selected s left join requested r using(physical_id)
                   where r.physical_id is not null or s.held or hash(s.physical_id)%128=0)
                   to {literal(target)} (format parquet,compression zstd)""")
            q=clean(dict(signature=sig,n=n,parent=totals[0],crossings=swap,sha=digest(target),rows=tab.to_dict('records')))
            save_json(ticket,q)
            parts.append(q)
            print('verified',k,n,swap,flush=True)
        db.read_parquet([str(dest/f'{i}.parquet') for i in range(33)]).create_view('sample')
        ratios=','.join(f'median({n}_{a}) as {n}_{a}' for a in [1,2] for n in names)
        table=db.sql(f"""select mode, floor(r) as lower_r,count(*) as n,{ratios} from sample
            where hash(physical_id)%128=0 and zone=3 group by all order by 1,2""").df()
        save_json(w/'variance.json',clean(dict(rows=table.to_dict('records'),fraction='hash mod 128 = 0',zone=3)))
    result=pd.DataFrame([z for q in parts for z in q['rows']]).groupby(['mode','zone','component','mag'],as_index=False).sum()
    assert result.n.sum()==FINITE and sum(q['parent'] for q in parts)==PARENT
    save_json(w/'applied.json',clean(dict(rows=result.to_dict('records'),states=digest(manifest),crossings=sum(q['crossings'] for q in parts),
         signatures=[q['sha'] for q in parts])))
    save_json(w/'summary.json',clean(dict(rows=PARENT,finite=FINITE,amendments=258785,area=original['area'],
        main_joint=result.loc[result['mode'].str.startswith('joint')&result.zone.eq(3),'n'].sum(),
        by_mode=result.groupby('mode').n.sum().to_dict(),coverage=result.groupby('zone').n.sum().to_dict(),
        application=result.drop(columns=['mode','zone','component','mag']).sum().to_dict())))

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    (summary if 'progress' in sys.argv else audit)(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
