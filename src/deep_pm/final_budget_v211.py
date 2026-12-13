"""Rebin read-only signed projections. Preserve HPM ownership replacements."""
from pathlib import Path
import os
import duckdb
import numpy as np
import pandas as pd
from .io import digest,save_json,read_summary
from .production_science_v27 import VARIANCE_TAGS,science_projection
from .alias_closure_v25 import literal
from .final_pairs_v211 import hist
from .final_external_v211 import describe,trend
from .chromatic_verify_v29 import uncertainty

def run(b):
    w=b/'v2.11'
    stage=b/'v2.9/adopted/v2.8/adoption'
    src=stage/'science/private_spectra.parquet'
    assert digest(src)==read_summary(w/'pairs.json')['spectra']
    f=pd.read_parquet(src)
    from .closure_scope_v210 import locate,read_scope
    f=f[f.valid & f['mode'].eq('joint_multi_epoch') & f.r.notna()]
    q=f[locate(f.ra.to_numpy(),f.dec.to_numpy(),*read_scope(b))==3]
    h=[hist(q,'r','pm_'+a,np.linspace(15,23.5,69),np.linspace(-60,60,121)) for a in 'en']
    print('multi QSO',len(q),flush=True)
    paths=[b/f'v2.7/main-production/closure/science-readback/{k}.parquet' for k in range(32)]
    with duckdb.connect() as db:
        db.execute('SET threads=48')
        db.execute("SET memory_limit='220GB'")
        db.execute("SET temp_directory=?",[os.environ['TMPDIR']])
        db.execute(f"ATTACH {literal(stage/'amendments.duckdb')} AS changed (READ_ONLY)")
        extra=db.sql('SELECT physical_id FROM changed.additions').fetchdf()
        stars={}
        for k,sha in read_summary(w/'external_inputs.json').items():
            p=w/('private_'+k+'.parquet')
            assert digest(p)==sha
            t=pd.read_parquet(p)
            t=t[t.r.between(21,23.5,inclusive='left')]
            a=t[t.matched & t.zone.eq(3)&t.early.eq(True)&t.late.eq(True)].copy()
            a['amended']=a.ground_id.isin(extra.physical_id)
            labels=[]
            for flag,g in a.groupby('amended'):
                labels.append(dict(amended=bool(flag),**describe(g)))
            alt=[]
            if k=='GPS1+':
                for ext,ax in zip(['RA','DE'],'en'):
                    y=a.dropna(subset=['pmM'+ext])
                    alt.append(dict(axis=ax,n=len(y),slopes={col:trend(y['adopted_'+ax],y[col])['slope']
                               for col in ['pm'+ext,'pmM'+ext,'other_'+ax]}))
            rows=[]
            for lo,hi in [(21,22),(22,23),(23,23.5)]:
                all_m=t[t.r.between(lo,hi,inclusive='left')]
                sub=a[a.r.between(lo,hi,inclusive='left')]
                rows.append(dict(lower=lo,all_opportunities=uncertainty(all_m),joint=uncertainty(sub),
                    common_modes=all_m.loc[all_m.matched,'mode'].value_counts().to_dict()))
            stars[k]=dict(lineage=labels,common=alt,mag=rows)
        save_json(w/'stars.json',dict(samples=stars,qso=h))
        print('stellar subsets complete',flush=True)
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=6) as pool:
            assert all(pool.map(lambda x:digest(x)==read_summary(x.with_suffix('.json'))['sha256'],paths))
        db.read_parquet([str(p) for p in paths]).create_view('old')
        db.execute('CREATE TEMP VIEW closed AS SELECT o.* FROM old o ANTI JOIN changed.aliases a ON a.previous_id=o.physical_id UNION ALL BY NAME '+science_projection('changed.additions'))
        cols=[f'approx_quantile({t}_{i},.5) AS {t}_{i}' for i in (1,2) for t in VARIANCE_TAGS]
        var=db.sql(f"""SELECT mode,floor(r) AS lower_r,count(*) n,{','.join(cols)}
                    FROM closed WHERE pm_e IS NOT NULL AND r>=18 AND r<23.5 GROUP BY ALL ORDER BY 1,2""").fetchdf()
        save_json(w/'variance.json',dict(rows=var.to_dict('records'),revised=len(extra),parts=len(paths)))
        print('variance',len(var),len(extra),flush=True)

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
