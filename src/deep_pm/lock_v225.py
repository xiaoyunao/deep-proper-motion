"""Preregistered metadata join. No science outcomes in the roster."""
from pathlib import Path
import os
import numpy as np
import pandas as pd
import healpy as hp
from .roles_v224 import db224
from .io import digest,read_summary,save_json
from .accept_quality_v223 import clean

B=Path(os.environ.get('PSCRATCH','.'))/'deep-proper-motion'
D=B/'v2.25'
A=B/'v2.24'
def loadpanel(cols=None):
    parts=[]
    for name in ['20','21']:
        p=B/f'v2.{name}/private_lock.parquet'
        assert digest(p)==read_summary(p.with_name('lock.json'))['source']
        parts.append(pd.read_parquet(p,columns=cols))
    g=pd.concat(parts,ignore_index=True)
    assert g.detection_id.is_unique and g.groupby('physical_id').sid.nunique().max()==1
    return g

def main():
    assert os.getenv('SLURM_JOB_ID')
    g=loadpanel('physical_id detection_id group night role split origin observation_time sid kind component r pointlike ra_deg dec_deg'.split())
    out=dict(program=digest(Path(__file__)),protocol=digest(Path('docs/protocol_v225.md')),plan=digest(Path('results/summary/v225_plan.json')),
       versions=[np.__version__,pd.__version__,hp.__version__],inputs=read_summary(D/'public/preflight.json')['hashes'])
    s=g.drop_duplicates('physical_id').copy()
    c=pd.read_parquet(A/'private_cluster_visits.parquet',columns=['physical_id','detection_id'])
    ga=pd.read_parquet(A/'private_gaia.parquet',columns=['physical_id'])
    assert set(c.detection_id)==set(g.loc[g.role=='cluster','detection_id'])
    with db224() as db:
        db.register('sub',s[['physical_id']])
        d=db.sql(f"""select i.physical_id,i.passes,i.star,i.competition,i.sdss_runs,i.span_years,i.primary_sample,
          i.confirmed,i.reference_used,i.trained,i.spec,i.r as project_r,i.held,i.maximum_group_leverage,i.edge,
          a.role as prior,a.reserve,a.fold as sector from read_parquet('{A}/private_index.parquet') i
          join sub using(physical_id) left join read_parquet('{A}/private_roles.parquet') a using(physical_id)""").df()
        out['versions'].append(db.sql("select version()").fetchone()[0])
    s=s.merge(d,how='left',validate='1:1')
    pix=hp.ang2pix(32,s.ra_deg.to_numpy(),s.dec_deg.to_numpy(),lonlat=True)
    s['cell']=pix
    s['sector']=s.sector.fillna(((pd.Series(hp.pix2ang(32,pix,lonlat=True)[0])+36)%360//72).astype(int)).astype(int)
    s['use']='history'
    q=s.role.eq('QSO') & s.spec.eq(True) & s.primary_sample.eq(True)&s.reserve.eq(False)&s.trained.eq(False)&s.reference_used.eq(False)
    s.loc[q & s.prior.isin(['dev','control'])&~s.confirmed.fillna(False),'use']='development'
    s.loc[q & s.prior.eq('test'),'use']='validate'
    s.loc[s.physical_id.isin(ga.physical_id),'use']='gaia'
    s.loc[s.role.eq('cluster'),'use']='cluster'
    for k in ('ref','anchor','HLC','GPS1+','ordinary','repeat','held','train'):
        s.loc[s.role.eq(k),'use']=k
    assert s.use.eq('cluster').sum()==1609 and s.use.eq('gaia').sum()==1612
    s=s.sort_values('sid')
    assert s.sid.is_unique
    out['rows']=[len(g),len(s),g.origin.nunique(),g.group.nunique(),g.night.nunique()]
    out['coverage']=s.groupby(['use','sector']).size().unstack(fill_value=0).to_dict('index')
    out['bands']=[]
    m=g[g.sid.isin(s.sid[s.use.eq('development')]) & g.r.between(20,23,inclusive='left') & g.pointlike].copy()
    for (band,lo),v in m.groupby(['kind',np.floor(2*m.r)/2]):
        out['bands'].append([band,lo,v.sid.nunique(),len(v),v.group.nunique(),v.night.nunique()])
    print(out['coverage'],out['bands'])
    items=D/'identity.parquet'
    assert not items.exists()
    s.to_parquet(items,index=False)
    out['identity']=digest(items)
    save_json(D/'public/lock.json',clean(out))

if __name__=='__main__':
    main()
