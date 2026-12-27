"""Signed-key projection; never issue legacy release commands."""
from pathlib import Path
import os,sys,time,hashlib,json,resource
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
import duckdb
from .io import digest,read_summary
from .unified_selection_v27 import observing_night
from .release_p0_v219 import RELEASE
from .alias_closure_v25 import literal

def save(p,obj):
    tmp=p.with_suffix('.pending')
    tmp.write_text(json.dumps(obj,allow_nan=False))
    tmp.replace(p)

def verify(p,s):
    if digest(p)!=s:raise ValueError(str(p))
    return str(p)

def select_sql():
    return """with data as (
    select s.physical_id, r.key_id, r.origin,s.status,s.mode,s.r,
    if(s.status='finite',d.ra_deg,r.ra_deg) as ra_deg,
    if(s.status='finite',d.dec_deg,r.dec_deg) as dec_deg,
    r.reference_epoch,d.pm_e,d.pm_n,d.cov4[6] as ve,d.cov4[16] as vn,d.cov4[8] as cen,
    d.sdss_var[1]+d.nsc_var[1]+d.floor_var[1]+d.photometric_var[1] as ind_e,
    d.sdss_var[2]+d.nsc_var[2]+d.floor_var[2]+d.photometric_var[2] as ind_n,
    coalesce(d.scan_zone,s.zone) as scan_zone,
    s.span_years,s.sdss_runs,s.nsc_nights,r.nsc_seasons,
    s.has_neighbour_competition as competition,
    r.sdss_native_types=[6] as sd6,len(r.sdss_native_types) as ntypes,
    r.median_nsc_class_star as star,r.run,late.night,
    r.cam,r.bands,r.nfit,r.edge,
    d.component,d.obs_gi,d.n_core,d.n_k as k,d.n_l as l,d.n_m as m,d.pointlike,
    d.dominant_group,d.maximum_group_leverage,d.reduced_mahalanobis,
    r.reference_used,r.holdout_reference,r.reference_count,s.held is not null as held,
    coalesce(d.cov_roundoff,false) as cov_roundoff,
    ((s.status='finite')!=(d.physical_id is not null) or
     r.key_id is null or r.status is distinct from s.status or r.mode is distinct from s.mode
     or r.r is distinct from s.r or r.ngroups<>r.nfit or
     (s.status='finite' and (d.reference_used is distinct from r.reference_used or
      d.holdout_reference is distinct from r.holdout_reference or
      r.reference_epoch is distinct from 2015.5 or
      not coalesce(isfinite(d.pm_e+d.pm_n+d.ra_deg+d.dec_deg) and d.component between 0 and 3,false)
      or not coalesce(ve>0 and vn>0 and isfinite(ve+vn+cen) and abs(cen)<=sqrt(ve*vn)*(1+1e-10)
        and abs((ind_e+d.shared_reference_var[1]+d.direct_coefficient_var[1]+d.reference_coefficient_cross[1])/ve-1)<1e-5
        and abs((ind_n+d.shared_reference_var[2]+d.direct_coefficient_var[2]+d.reference_coefficient_cross[2])/vn-1)<1e-5,false)))) as bad
    from scope223 s left join members223 r using(physical_id) left join state223 d using(physical_id)
    left join late on r.expname=late.expname),
    flags as (select *,scan_zone=3 and starts_with(mode,'joint') as main_joint,
      (if(r<23.5,1,0)+if(sd6,2,0)+if(star>=0.8,4,0)+if(not competition,8,0)+
       if(not reference_used,16,0)+if(span_years>=10,32,0)+if(ve<=100 and vn<=100,64,0))::utinyint as passes
       from data)
    select *, main_joint and mode='joint_multi_epoch' as primary_sample,
      primary_sample and (passes&6)>0 as loose,
      primary_sample and passes=127 as high_quality from flags"""

def cut():
    return """select physical_id,origin,status,mode,r,ra_deg,dec_deg,reference_epoch,
        sdss_native_types,median_nsc_class_star,nsc_seasons,
        regexp_replace(list_filter(groups,g->starts_with(g,'SDSS:'))[1],':[^:]+$','') as run,
        list_filter(groups,g->not starts_with(g,'SDSS:'))[1] as expname,
        array_to_string(instruments,'|') as cam,array_to_string(bands,'|') as bands,
        len(fit_ids)::int as nfit,len(groups)::int as ngroups,
        owner is distinct from origin as edge from """
def run():
    assert os.environ.get('SLURM_JOB_ID')
    start=time.monotonic()
    b=Path(os.environ['PSCRATCH'])/'deep-proper-motion';w=b/'v2.23'
    p=w/'index';p.mkdir(exist_ok=True)
    j=b/'v2.12/production';o=b/'v2.7/main-production';q=b/'v2.10/scope'
    receipt=read_summary(verify_path(j.parent/'release.json',RELEASE))
    for f,s in receipt['inputs'].items():verify(j.parent/f,s)
    scope=read_summary(verify_path(q/'scope.json',read_summary(b/'v2.10/release.json')['scope']))
    times=b/'v2.10/active/times.parquet'
    tm=pd.read_parquet(verify(times,read_summary(times.with_name('exposures.json'))['sha']))
    tm=tm.rename(columns={'group':'expname','tt':'observation_time'})
    tm['night']=observing_night(tm.assign(survey='NSC',exposure_id=tm.expname))
    assert tm.expname.is_unique
    arc=o/'closure/science-readback'
    key=read_summary(arc/'key_partitions.json')
    ch=b/'v2.9/adopted/v2.8/adoption/amendments.duckdb'
    verify(ch,read_summary(b/'v2.9/release.json')['amendment_database'])
    files=read_summary(j/'private_state_manifest.json')['files']
    entries=pd.DataFrame({'name':[x['core'] for x in read_summary(b/'v2.4/joint/registration/private_full_coordinate_plan.json')['cores']]})
    con=duckdb.connect()
    exe=con.execute
    cpu=int(os.environ['NCPU'])
    exe(f"set threads={cpu};set memory_limit='{int(cpu*2.65)}GB';set preserve_insertion_order=false;set max_temp_directory_size='185GiB'")
    exe("set temp_directory=?",[os.environ['TMPDIR']])
    con.register('late',tm[['expname','night']])
    con.register('entries',entries)
    exe(f"attach {literal(ch)} as changed (read_only)")
    exe(f"attach {literal(o/'closure/master.duckdb')} as srcdb (read_only)")
    keys=w/'keymap'
    budget='keymap.json'
    def show(*s):print(int(time.monotonic()-start),*s,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
    def guard():
        stat=os.statvfs(w)
        if stat.f_bavail*stat.f_frsize<650*2**30 or stat.f_favail<220000:raise OSError("volume limit")
    guard()
    def check(f):
        a=o/'origins'/f
        return verify(a,read_summary(a.with_suffix('.json'))[a.name])
    def parquet(paths,name):
        t=con.read_parquet(paths,union_by_name=name=='state223')
        if name=='state223' and 'cov_roundoff' not in t.columns:
            t=t.project('*, false as cov_roundoff')
        t.create_view(name,replace=True)
    def bucket(i):
        guard()
        target=p/f'{i:02}.parquet';ticket=target.with_suffix('.json')
        sig=[RELEASE,scope['parts'][f'{i}.parquet'],digest(Path(__file__))]
        if ticket.exists():
            t=read_summary(ticket)
            assert t['signature']==sig
            verify(target,t['sha']);return
        show('start',i)
        if i==32:
            names=['motion.parquet']
            exe('create or replace temp view members223 as select d.*,a.key_id,a.reference_used,a.holdout_reference,a.reference_count from ('+cut()+'changed.additions) d join changed.additions a using(physical_id)')
        else:
            names=[s+'.parquet' for s, in con.sql(f'select name from entries where hash(name)%32={i}').fetchall()]
            with ThreadPoolExecutor(min(16,cpu)) as pool:
                paths=list(pool.map(check,names))
            parquet(paths,'raw223')
            parquet([verify(arc/f,s) for f,s in key.items() if f'/bucket={i}/' in f],'accepted223')
            parquet(str(keys/f'part={i}/*.parquet'),'ids223')
            exe("""create or replace temp view members223 as select d.*,a.key_id,r.reference_used,r.holdout_reference,r.reference_count
                from ("""+cut()+"""raw223) d join accepted223 r using(physical_id,origin)
                join ids223 a using(physical_id,origin)""")
        with ThreadPoolExecutor(min(16,cpu)) as pool:
            paths=list(pool.map(lambda n:verify(j/'delta'/n,files[n]),[f for f in names if f in files]))
        parquet(paths,'state223')
        parquet(verify(q/f'{i}.parquet',sig[1]),'scope223')
        show('signed',i,len(names),len(paths))
        partial=target.with_suffix('.partial')
        exe(f'copy ({select_sql()}) to {literal(partial)} (format parquet, compression snappy, row_group_size 100000)')
        parquet(str(partial),'x223')
        row=con.sql("""select count(*),count(distinct physical_id),count(distinct key_id),countif(bad),
           countif(status='finite'),countif(main_joint),countif(primary_sample),countif(high_quality),
           countif(key_id<0),countif(nsc_nights>0 and night is null) from x223""".replace('countif(','count_if(')).fetchone()
        ref=con.sql("select count(*),count_if(status='finite') from scope223").fetchone()
        state=con.sql('select count(*) from state223').fetchone()[0]
        show('closure',i,row,ref,state)
        assert ref[0]==row[0]==row[1]==row[2] and not row[3] and row[4]==state==ref[1] and row[8]==(row[0] if i==32 else 0)
        partial.replace(target)
        save(ticket,dict(signature=sig,n=row,sha=digest(target),bytes=target.stat().st_size,files=len(paths)))
    bucket(32)
    if not (w/budget).exists():
        if keys.exists():raise RuntimeError('check incomplete key partitions')
        show('keys')
        exe(f"""copy (select physical_id,origin,key_id,hash(origin)%32 as part from srcdb.picked)
             to {literal(keys)} (format parquet,compression snappy,partition_by(part))""")
        save(w/budget,{'inputs':RELEASE,'files':len(list(keys.glob('*/*.parquet')))})
        show('ready')
    for i in range(32):bucket(i)
    parts=[read_summary(p/f'{i:02}.json') for i in range(33)]
    assert sum(r['files'] for r in parts)==len(files)
    save(w/'receipts/index.json',dict(parts=parts,seconds=time.monotonic()-start))
def verify_path(p,s):
    verify(p,s);return p
if __name__=='__main__':run()
