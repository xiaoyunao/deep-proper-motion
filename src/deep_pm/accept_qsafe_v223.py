"""Bounded, receipted joins for P3. The external scorer retains its original bytecode."""
from pathlib import Path
import gc
import os
import resource
from time import monotonic
import duckdb
import numpy as np
import pandas as pd
from . import accept_quality_v223 as q
from .io import digest,read_summary,save_json

METRICS='8392d1d8d4cae5138fc205752592a64bf8efe7d01e60f54797e197db5f684909'
ORIGINAL=q.jack
START=monotonic()

def trace(*args):
    print(round(monotonic()-START,2),'peak_KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,*args,flush=True)

def complete_case(x,y,groups):
    valid=np.logical_and.reduce([pd.notna(a) for a in groups.values()])
    out=ORIGINAL(x,y,groups)
    if valid.sum()>=10 and not valid.all():
        g={k:a[valid] for k,a in groups.items()}
        out['available']=dict(n=int(valid.sum()),**ORIGINAL(x[valid],None if y is None else y[valid],g))
    return out

def session():
    db=duckdb.connect()
    db.execute("set threads=8;set memory_limit='24GB';set preserve_insertion_order=false;set max_temp_directory_size='50GB'")
    db.execute('set temp_directory=?',[os.environ['TMPDIR']])
    return db

def cached(path,stamp,writer):
    receipt=path.with_suffix('.json')
    if not receipt.exists():
        part=path.with_suffix('.part')
        meta=writer(part)
        part.replace(path)
        save_json(receipt,dict(inputs=stamp,sha=digest(path),meta=meta))
    rec=read_summary(receipt)
    assert rec['inputs']==stamp and rec['sha']==digest(path)
    return rec


def labels(db,paths,path):
    assert path.name=='labels.part' and path.parent.name=='private_quality_parts' and path.parent.parent.name=='v2.23'
    for key,source in paths.items():db.read_parquet(source).create_view(key)
    db.execute("""create temp table admission as
        select external as physical_id, q, r as historical_r, mode as historical_mode, reference_r as spec_r,
               xiao_pm_e,xiao_pm_n,nsc_pm_e,nsc_pm_n
        from spectra where valid and isfinite(pm_e+pm_n)""")
    trace('admission')
    a=db.sql("select count(*),count(distinct physical_id),count(distinct q) from admission").fetchone()
    assert a[0]==a[1]==a[2]
    # Identical to final_model_v211.colour + chromatic_model_v29.regress.
    db.execute("""create temp table tr as
       with t as (select * from training where role='train' and not night_test and not cell_test),
       g as (select physical_id,sum(var_gi)*if(count(*)>2,pi()/2,1)/(count(*)::double**2) as p22
             from t where isfinite(var_ri) and isfinite(var_gi) and isfinite(cov_ri_gi) group by 1)
       select distinct t.physical_id from t join g using (physical_id)
       where t.supported and g.p22 between 0 and .25 and t.kind in ('APO/r','DECam/g','DECam/r','DECam/z')""")
    trace('training',a)
    db.execute("""create temp table val as
       select physical_id,primary_instrument as main_cam,geom.secz
       from identities left join (select physical_id, median(sec_z) as secz from geometry
       where sec_z between 1 and 5 and kind in ('DECam/g','DECam/r','DECam/z') group by 1) geom using(physical_id)""")
    trace('confirmation')
    roles=db.sql("""select (select count(*) from tr),(select count(*) from val),
                          (select count(*) from tr inner join val using (physical_id))""").fetchone()
    assert not roles[2]
    db.execute("""create temp table labels as
        select a.* exclude(q),tr.physical_id is not null as trained,
               val.physical_id is not null as confirmed,main_cam,secz
        from admission a left join tr using(physical_id) left join val using(physical_id)""")
    trace('labels',roles)
    db.execute(f"copy labels to '{path}' (format parquet, compression zstd)")
    return dict(spectra=a[0],train=roles[0],confirm=roles[1],overlap=roles[2])

def project_part(db,src,lab,out):
    db.read_parquet(str(src)).create_view('ix')
    db.read_parquet(str(lab)).create_view('labels')
    cam='i.cam'
    db.execute(f"""copy (
       select i.physical_id,hash(i.physical_id,223) as draw, i.mode,i.scan_zone,i.r,
              i.ra_deg,i.dec_deg,i.pm_e,i.pm_n,i.ve,i.cen,i.vn,i.ind_e,i.ind_n,
              i.sdss_runs,i.nsc_nights,i.span_years,i.run,i.night,i.dominant_group,
              i.pointlike,i.high_quality,i.loose,i.competition,i.k,i.held,i.obs_gi,i.component,
              i.edge,i.maximum_group_leverage,i.nfit,i.passes,
              (i.holdout_reference and not i.reference_used and i.reference_count=1) as check_held,
              l.physical_id is not null as spec,l.* exclude (physical_id,main_cam),{cam} as cam
       from ix i left join labels l using (physical_id)
       where i.status='finite' and i.mode in ('joint_multi_epoch','joint_two_epoch')
             and i.scan_zone in (1,3)
             and (l.physical_id is not null or (i.held and i.scan_zone=3)))
       to '{out}' (format parquet,compression zstd)""")

def freeze(ix,paths,signature,d):
    tmp=d/'private_quality_parts'
    tmp.mkdir(exist_ok=True)
    lab=tmp/'labels.parquet'
    def build(part):
        trace('begin inputs')
        with session() as db:return labels(db,paths,part)
    base=cached(lab,signature,build)
    allparts=[]
    for src in ix:
        def write(part):
            with session() as db:
                project_part(db,src,lab,part)
                return db.read_parquet(str(part)).count('*').fetchone()[0]
        dest=tmp/src.name
        trace('begin bucket',src.stem)
        ticket=cached(dest,[signature,base['sha'],src.stem],write)
        trace('bucket',src.stem,ticket['meta'])
        allparts.append(str(dest))
    raw=d/'private_quality_frozen.parquet'
    trace('merging projections')
    with session() as db:
        db.read_parquet(allparts).create_view('combined')
        part=raw.with_suffix('.part')
        db.execute(f"copy combined to '{part}' (format parquet,compression zstd)")
        part.replace(raw)
    save_json(d/'quality_join.json',dict(inputs=signature,sha=digest(raw),scope=base['meta']))

def run(b):
    assert digest(Path(q.__file__))==METRICS
    ix,paths,signature=q.ticket(b)
    from inspect import getsource
    from hashlib import sha256
    signature['partition']=sha256((getsource(labels)+getsource(project_part)+getsource(freeze)).encode()).hexdigest()
    d=b/'v2.23'
    raw=d/'private_quality_frozen.parquet'
    done=d/'quality_join.json'
    if not done.exists():freeze(ix,paths,signature,d)
    rec=read_summary(done)
    assert rec['inputs']==signature and rec['sha']==digest(raw)
    q.jack=complete_case
    try:
        for tag,select,func in [('qso','spec',lambda x:q.process_qso(b,x)),('held','held',q.process_held)]:
            target=d/('quality_'+tag+'.json')
            if target.exists():
                old=read_summary(target)
                assert old['inputs']==signature and old['code']==METRICS and old['driver']==digest(Path(__file__))
                continue
            trace('table',tag)
            with session() as db:sample=q.read_panel(db,raw,select)
            trace('panel',tag,len(sample))
            result=func(sample)
            save_json(target,q.clean(dict(inputs=signature,code=METRICS,driver=digest(Path(__file__)),data=result)))
            trace('saved',tag,len(sample))
            del sample,result
            gc.collect()
    finally:q.jack=ORIGINAL

if __name__=='__main__':
    assert os.environ.get('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')

