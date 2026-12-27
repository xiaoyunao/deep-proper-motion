"""Exact projection aggregates and equal solid angle cells. No motion fitting."""
from pathlib import Path
import os,time,sys
import numpy as np
import pandas as pd
import duckdb
from .io import read_summary,digest
from .accept_index_v223 import save,verify
from .unified_model_v212 import clean
from .stellar_groups_v219 import _cluster_sample,ngc
CELL="(floor(ra_deg%360)::integer+360*least(119,floor(60*(1+sin(radians(dec_deg))))::integer))"
GROUP=['mag','colour','speed','comp','density','edge','baseline','runs','nights','class','cam','nobs','lever','zone']
BINS="""case when r is null then -1 when r<20 then 0 else floor(r)::int end mag,
  case when obs_gi is null then -99 else greatest(-2,least(8,floor(2*obs_gi)::int)) end colour,
  case when pm_e is null then -1 when hypot_pm<50 then 0 when hypot_pm<100 then 1 when hypot_pm<300 then 2 when hypot_pm<1000 then 3 when hypot_pm<2000 then 4 else 5 end speed,
  coalesce(component,-1) comp,edge,
  case when span_years is null then -1 when span_years<1/365.25 then 0 when span_years<1 then 1 when span_years<5 then 2 when span_years<10 then 3 when span_years<15 then 4 when span_years<20 then 5 else 6 end baseline,
  least(6,sdss_runs) runs,least(16,nsc_nights) nights,cast(key_id<0 as int) as class,coalesce(cam,'?') cam,
  least(32,nfit) nobs,case when maximum_group_leverage is null then -1 else floor(maximum_group_leverage*10)::int end lever,scan_zone as zone"""
def sums():
    q=['count(*) as n','count_if(loose) as loose_n','count_if(high_quality) as hq',
       'count_if(status=\'finite\') as solved','count_if(main_joint) as joint','count_if(key_id<0) as amendments',
       'count_if(star is null) as no_class','count_if(ntypes is null or ntypes=0) as no_type',
       'count_if(competition is null) as missing_neighbour','count_if(span_years is null) as missing_span',
       'count_if(reference_used) as training','count_if(held) as nheld','count_if(r is null) as no_r',
       'count_if(obs_gi is null) as no_colour','count_if(ve is null) as no_err',
       'count_if(nsc_nights>0 and night is null) as no_night_key','count_if(sdss_runs>0 and run is null) as no_run_key']
    for j in range(7):
        bit=2**j
        q.extend([f'count_if((passes&{bit})=0) as fail{j}',f'count_if((passes&{bit*2-1})={bit*2-1}) as step{j}'])
    for field in ('k','l','m','n_core'):
        q.extend([f'count_if({field}>0) as any_{field}',f'sum({field}) as visits_{field}'])
    return ','.join(q)
def aggregate(db,p,d):
    ticket=read_summary(p.with_suffix('.json'))
    out=d/p.with_suffix('.json').name
    sig=[ticket['sha'],digest(Path(__file__))]
    if out.exists():
        assert read_summary(out)['sign']==sig
        return
    verify(p,ticket['sha'])
    db.read_parquet(str(p)).create_view('f',replace=True)
    db.execute(f"""create or replace temp table narrow as select *,{CELL} as cell,
         sqrt(pm_e*pm_e+pm_n*pm_n) as hypot_pm,case when primary_sample then 'multi' when main_joint then 'two' else 'other' end as kind
         from f""")
    df=db.sql("select scan_zone,status,mode,count(*) n,count_if(r is not null) known,count_if(key_id<0) revised,count_if(holdout_reference) holdout,count_if(reference_used) trained,count_if(cov_roundoff) rounded from narrow group by all").df()
    flow=db.sql("select kind,"+sums()+" from narrow group by all").df()
    mask=db.sql('select kind,passes,count(*) n from narrow group by all').df()
    stats=db.sql(f"""with t as (select kind,high_quality,loose,passes,{BINS} from narrow)
        select kind,{','.join(k for k in GROUP if k!='density')},count(*) n,count_if(high_quality) hq,count_if(loose) loose_n,count_if(passes=127) pass_all
        from t group by grouping sets ({','.join('(kind,'+k+')' for k in GROUP if k!='density')})""").df()
    sky=db.sql("""select cell,count(*) as n,count_if(scan_zone=3) as main_n,count_if(status='finite') as solved,
        count_if(primary_sample) as nprim,count_if(loose) as nloose,count_if(high_quality) as nhq,
        count_if(primary_sample and r>=22) as faint,count_if(primary_sample and r is not null) as known,
        count_if(primary_sample and sdss_runs=1) single_n,count_if(primary_sample and edge) edge_n,
        count_if(primary_sample and k>0) k,count_if(primary_sample and l>0) l,count_if(primary_sample and m>0) m,
        count_if(primary_sample and lower(cam) like '%decam%') decam,
        count_if(primary_sample and starts_with(dominant_group,'SDSS:')) sd,
        count_if(primary_sample and maximum_group_leverage>.5) high_leverage,
        sum(if(primary_sample,sdss_runs,0)) runs,sum(if(primary_sample,nsc_nights,0)) nights,
        sum(if(primary_sample,span_years,0)) span,sum(if(primary_sample,sqrt(ve),0)) se,
        sum(if(primary_sample,sqrt(vn),0)) sn,sum(if(primary_sample,nfit,0)) obs,
        count_if(primary_sample and component=0) c0,count_if(primary_sample and component=1) c1,
        count_if(primary_sample and component=2) c2,count_if(primary_sample and component=3) c3
        from narrow group by cell""").df()
    sky.to_parquet(out.with_suffix('.parquet'),index=False)
    save(out,clean(dict(sign=sig,status=df.to_dict('records'),flow=flow.to_dict('records'),
           mask=mask.to_dict('records'),stats=stats.to_dict('records'),map=digest(out.with_suffix('.parquet')))))
    print('done',p.name,int(df.n.sum()),flush=True)

def groups(db,b,root):
    prev=b/'v2.22/stable'
    from .accept_external_v223 import PROOF
    receipt=read_summary(Path(verify(prev/'private_index_eval.json',PROOF['eval'])))
    cluster=[];draw=[]
    for rec in receipt:
        part=prev/rec['folder']
        verify(part/'src',rec['hash']['src'])
        src=pd.read_parquet(part/'src')
        use=src.role.eq('cluster').values
        if not use.any():continue
        for f in ['pm','full.npz']: verify(part/f,rec['hash'][f])
        pm=pd.read_parquet(part/'pm')
        m=pm[pm.label.eq('J')].set_index('sid').loc[src.sid[use],['e','n']].values
        with np.load(part/'full.npz') as f:
            draw.append(f['Jresponse'][use][:,:,[1,3]])
        cluster.append(src.loc[use,['physical_id','early','late']].assign(e=m[:,0],n=m[:,1]))
    g=pd.concat(cluster,ignore_index=True);syn=np.concatenate(draw)
    assert g.physical_id.is_unique
    ct=pd.read_parquet(b/'v2.16/new/private_cluster.parquet')
    g=g.join(ct.set_index('physical_id')[['on','faint','stratum']],on='physical_id')
    db.register('wanted',g[['physical_id']])
    db.read_parquet(str(root/'index/*.parquet')).create_view('all223')
    matches=db.sql("""select physical_id,pm_e,pm_n,high_quality,primary_sample,run,night,ind_e,ind_n
                      from all223 semi join wanted using(physical_id)""").df()
    g=g.join(matches.set_index('physical_id'),on='physical_id')
    assert len(g)==len(matches)==len(syn) and g.high_quality.notna().all()
    delta=abs(g[['pm_e','pm_n']].values-g[['e','n']].values).max()
    assert delta<1e-5,delta
    out={'delta':delta,'reference':ngc.REF,'sets':{}}
    for key,z in [('all',g),('multi',g[g.primary_sample]),('recommended',g[g.high_quality])]:
        result={'n':len(z),'counts':z.groupby(['on','faint']).size().to_dict(),
                'groups':[z[k].nunique() for k in ['stratum','early','late','run','night']]}
        for name,factor in [('raw',1),('matched',1),('background',1),('background',.5),('background',1.5)]:
            if z.faint.nunique()<2:continue
            v=_cluster_sample(z,name,ngc.RATIO*factor)
            if v is None:continue
            t,x,y=v
            row={}
            for group,u in [('bright',x),('faint',y),('diff',y-x)]:
                mu=t[['pm_e','pm_n']].values
                dx=u@mu
                ds=np.einsum('n,ndp->dp',u,syn[t.index])
                rng=np.random.default_rng(223)
                r=rng.exponential(size=(1024,len(t)))
                def rn(w):
                    h=r*w
                    return h/h.sum(axis=1)[:,None]
                w=rn(x) if group=='bright' else rn(y) if group=='faint' else rn(y)-rn(x)
                sim=w@mu+(ds-ds.mean(0))[np.arange(len(w))%48]
                row[group]=dict(pm=dx,offset=dx-ngc.REF if group!='diff' else dx,
                    independent=np.sqrt((u*u)@t[['ind_e','ind_n']].values),
                    shared=np.std(ds,axis=0,ddof=1),ci=np.percentile(sim,[2.5,97.5],axis=0))
            result[name+str(factor)]=row
        out['sets'][key]=result
    g.to_parquet(root/'private_cluster_check.parquet',index=False)
    np.save(root/'private_cluster_response.npy',syn)
    save(root/'receipts/cluster.json',clean(out))
def main():
    assert os.environ.get('SLURM_JOB_ID')
    b=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    root=b/'v2.23';d=root/'aggregation';d.mkdir(exist_ok=True)
    with duckdb.connect() as db:
        db.execute("set threads=24;set memory_limit='65GB';set preserve_insertion_order=false;set max_temp_directory_size='80GiB'")
        db.execute('set temp_directory=?',[os.environ['TMPDIR']])
        if 'cluster' in sys.argv:groups(db,b,root);return
        paths=sorted((root/'index').glob('*.parquet'))
        assert len(paths)==33 and (root/'receipts/index.json').exists()
        start=time.monotonic()
        for path in paths:aggregate(db,path,d)
        sky=pd.concat([pd.read_parquet(d/p.name) for p in paths]).groupby('cell').sum().reset_index()
        sky.to_parquet(root/'sky.parquet',index=False)
        sky.to_csv(root/'receipts/sky.csv.gz',index=False,float_format='%.6f')
        outputs={}
        for k in ['status','flow','mask','stats']:
            t=pd.concat([pd.DataFrame(read_summary(d/p.with_suffix('.json').name)[k]) for p in paths])
            cols={'status':['scan_zone','status','mode'],'flow':['kind'],'mask':['kind','passes'],'stats':['kind']+[v for v in GROUP if v!='density']}[k]
            z=t.groupby(cols,dropna=False,as_index=False).sum(numeric_only=True)
            outputs[k]=z.to_dict('records')
        outputs['seconds']=time.monotonic()-start
        save(root/'receipts/maps.json',clean(outputs))
        groups(db,b,root)
if __name__=='__main__':main()
