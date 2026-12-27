"""Complete camera names in the atlas using native codes. No PM updates."""
from pathlib import Path
import os
import duckdb
import pandas as pd
from .io import read_summary,digest
from .accept_index_v223 import save
from .accept_maps_v223 import CELL
INSTRUMENTS={'decam':('c4d','decam'),'mosaic':('k4m','mosaic3'),'prime':('ksb','90prime')}

def expressions():
    return ','.join(f"count_if(contains('|'||lower(cam)||'|','|{a}|') or contains('|'||lower(cam)||'|','|{b}|')) as {k}"
                    for k,(a,b) in INSTRUMENTS.items())
def run(d):
    f=d/'receipts/cameras.json'
    if f.exists():
        e=read_summary(f)
        assert e['code']==digest(Path(__file__)) and e['map']==digest(d/'sky_catalogue.parquet')
        assert e['csv']==digest(d/'receipts/conditions.csv.gz')
        return
    sky=pd.read_parquet(d/'sky.parquet').set_index('cell')
    m=read_summary(d/'receipts/maps.json')
    stat=[x for x in m['stats'] if x['kind']=='multi' and x['cam'] is not None]
    targets={k:sum(x['n'] for x in stat if set(x['cam'].lower().split('|'))&set(aliases)) for k,aliases in INSTRUMENTS.items()}
    assert sum(x['n'] for x in stat)==sky.nprim.sum()==262680024
    with duckdb.connect() as db:
        db.execute("set memory_limit='22GB';set threads=14;set preserve_insertion_order=false")
        db.execute('set temp_directory=?',[os.environ['TMPDIR']])
        db.read_parquet(str(d/'index/*.parquet')).create_view('t')
        c=db.sql(f"""select {CELL} as cell,count(*) as nprim,{expressions()},
                    count_if(k=n_core and n_core>0) as full_k,count_if(l=n_core and n_core>0) as full_l,
                    count_if(m=n_core and n_core>0) as full_m,
                    count_if(competition) as competitors, count_if(obs_gi is null) as no_gi
                    from t where primary_sample group by cell""").df().set_index('cell')
        support=db.sql("""select mode,high_quality,count(*) n,sum(nfit) detections,sum(sdss_runs) runs,
                          sum(nsc_nights) nights,sum(nsc_seasons) seasons,count_if(sdss_runs=1) as single_run,
                          count_if(nsc_nights=1) as single_night,count_if(nsc_nights>1) as many_nights,
                          count_if(nsc_seasons>1) as many_seasons, count_if(span_years>=10) as ten_years,
                          count_if(span_years>=20) as twenty_years,count_if(span_years<1) as short_span,
                          count_if(edge) as at_edge,count_if(maximum_group_leverage>.5) as high_leverage,
                          count_if(n_core>0) as core,count_if(obs_gi is null) as no_colour,
                          count_if(r is null) as no_mag
                          from t group by all""").df()
    assert len(c)==(sky.nprim>0).sum() and c.nprim.eq(sky.nprim.loc[c.index]).all()
    assert all(targets[k]==c[k].sum() and targets[k]>0 for k in targets)
    final=sky.drop(columns='decam').join(c.drop(columns='nprim'))
    cols=list(c.drop(columns='nprim'))
    final[cols]=final[cols].fillna(0).astype('int64')
    final.reset_index().to_parquet(d/'sky_catalogue.parquet',index=False)
    export=d/'receipts/conditions.csv.gz'
    public=final.copy()
    small=public.nprim.lt(10)
    withheld={k:int(public.loc[small,k].sum()) for k in targets}
    public.loc[small,public.columns.difference(['n','main_n','solved','nprim','nloose','nhq'])]=None
    public.to_csv(export,float_format='%.6f')
    save(f,dict(original=digest(d/'sky.parquet'),map=digest(d/'sky_catalogue.parquet'),csv=digest(export),
                code=digest(Path(__file__)),aliases=INSTRUMENTS,targets=targets,withheld=withheld,
                support=support.to_dict('records')))
    print(targets,flush=True)
if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion/v2.23')
