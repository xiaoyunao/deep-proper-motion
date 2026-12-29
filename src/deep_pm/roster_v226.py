"""Read only pre-outcome columns. Prior exposure to T is an exclusion, not a new role."""
import os,time,hashlib
from pathlib import Path
import numpy as np,pandas as pd
from .catalogue_v223 import Catalogue,AMEND,J
from .io import read_summary,save_json,digest
from .accept_quality_v223 import clean
from .roles_v224 import db224
B=Path(os.environ.get('PSCRATCH','.'))/'deep-proper-motion'
D=B/'v2.26'
P=D/'public'
A=B/'v2.24'
W=B/'v2.23'
R=Path('results/summary')
def read(name):return read_summary(R/(name+'.json'))
def seal(name,x):save_json(P/(name+'.json'),clean(x))
def pack(q,path):
    tmp=path.with_suffix('.writing')
    q.to_parquet(tmp,index=False,compression='zstd')
    tmp.replace(path)
    return digest(path)
def check():
    assert os.getenv('SLURM_JOB_ID') and __debug__
    assert digest(B/'v2.12/release.json')==read('v225_plan')['J']
    assert digest(W/'release.json')==read('v225_plan')['release']
    assert digest(B/'v2.25/ledger.json')==digest(R/'v225_ledger.json')
    assert digest(D/'task.md')==read('v226_plan')['task']
def main():
    print('init',flush=True);check();print('signed',flush=True)
    with Catalogue(W/'release.json') as cat:
        assert len(cat.fileset)==33
        for f,m in zip(cat.fileset,cat.meta['partitions']):
            assert read_summary(f.with_suffix('.json'))==m
        print('cat',flush=True)
    old=read('v224_roles')
    paths=[A/f'private_{k}.parquet' for k in ('index','roles')]
    for p,v in zip(paths,old['hashes']):assert digest(p)==v
    prev=B/'v2.25/roles.parquet'
    assert digest(prev)==read_summary(prev.parent/'public/prepare.json')['sha']
    s=pd.read_parquet(prev,columns=['physical_id','origin','use'])
    print(s.groupby('use').size(),flush=True)
    with db224() as db:
        db.execute("set threads=6;set memory_limit='17GB'")
        db.register('oldpanel',s)
        for f,k in zip(paths,['ix','ro']):db.read_parquet(str(f)).create_view(k)
        print('ix',flush=True)
        db.execute("""create temp table q as select i.physical_id,i.origin,i.r,i.sdss_runs,i.nsc_nights,
          i.cam,i.passes,i.pointlike,i.component,i.key_id,i.obs_gi,i.span_years,i.ra_deg,i.dec_deg,
          i.spec,i.confirmed,i.high_quality,a.role,a.fold,a.pix,a.reserve,i.star,
          b.physical_id is not null as seen,
          i.origin in (select origin from oldpanel where "use" in ('HLC','GPS1+','cluster','gaia')) as ext
          from ix i inner join ro a using (physical_id) left join oldpanel b using(physical_id)
          where i.primary_sample and i.scan_zone=3 and i.status='finite' and i.mode='joint_multi_epoch'
          and i.r>=21 and i.r<23 and a.role in ('dev','test','control','galaxy')
          and not i.trained and not i.reference_used and not i.competition and (i.spec or a.role='galaxy')""")
        check0=db.sql("select role,floor(i.r),i.high_quality,count(*),count(*) filter(where i.pointlike) from ix i join ro a using(physical_id) where i.spec and i.r>=21 and i.r<23 and role in ('dev','test','control') group by all order by all").fetchall()
        print(check0,flush=True)
        assert [list(x) for x in check0]==[x[:4]+[x[-1]] for x in old['design']]
        info=db.sql('select role,spec,reserve,ext,seen,count(*),count(distinct origin) from q group by all').fetchall()
        f=db.sql('select * from q where not reserve and not ext and not seen order by origin,physical_id').df()
        assert f.physical_id.is_unique
        sha=pack(f,D/'parent.parquet')
        print('ready',len(f),f.component.value_counts(),flush=True)
        d=f[f.spec].copy()
        d['dark']=d.pointlike&(d.r>=22)&d.role.eq('test')
        d['bright']=d.pointlike&(d.r<22)&d.role.eq('test')
        d['multi']=d.sdss_runs>1
        u=d.groupby('origin').agg(n=('r','size'),dark=('dark','sum'),bright=('bright','sum'),repeat=('multi','mean'),fold=('fold','first'),night=('nsc_nights','median'))
        u=u[~u.index.isin(s.origin)].copy()
        u['density']=pd.qcut(u.n.rank(method='first'),4,labels=False)
        u['stripe']=(u.repeat>.75).astype(int)
        u['key']=u.index.map(lambda a:hashlib.sha256(('226:'+str(a)).encode()).hexdigest())
        u=u.sort_values('key')
        print(u.describe(),u.groupby(['fold','density']).dark.agg(['mean','size']),flush=True)
        index=pack(u.reset_index(),D/'order.parquet')
        seal('roster',dict(historical=check0,flow=info,parent=sha,order=index,n=len(f),counts=u.groupby(['fold','density','stripe']).agg({'n':'size','dark':'sum','bright':'sum'}).to_dict('index')))
if __name__=='__main__':main()
