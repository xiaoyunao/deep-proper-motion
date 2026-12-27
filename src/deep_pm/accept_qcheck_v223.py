"""Independent P5 check. DuckDB order statistics on retained J and identity receipts."""
from pathlib import Path
import os
import duckdb
import numpy as np
from .io import digest,read_summary

def verify(path,sha):
    if digest(path)!=sha:raise ValueError('QSO receipt '+path.name)
    return str(path)

def derive(db,summary):
    db.execute("""create temp table cold as select a.physical_id,a.r,a.pm_e,a.pm_n,
                    a.ve,a.vn,a.confirmed,a.trained,b.physical_id is not null as has_id
                   from frozen a left join confirmation b using(physical_id)
                   where spec and scan_zone=3 and mode='joint_multi_epoch'""")
    n,nid,wrong,overlap,panel=db.sql("""select count(*), count(distinct physical_id),
        count_if(has_id is distinct from confirmed), count_if(has_id and trained), count_if(has_id)
        from cold""").fetchone()
    if n!=nid or wrong or overlap or panel!=summary['confirm_multi']:raise ValueError('QSO identity')
    out=[]
    for lo,hi in [(20,21),(21,22),(22,23),(23,23.5)]:
        params=db.execute("""select count(*),median(pm_e),median(pm_n),
           quantile_cont(sqrt(pm_e*pm_e+pm_n*pm_n),0.68),
           count_if(abs(pm_e)<=sqrt(ve)),count_if(abs(pm_n)<=sqrt(vn))
           from cold where has_id and r>=? and r<?""",[lo,hi]).fetchone()
        known=summary['confirmations'][str(lo)]
        if params[0]!=known['n']:raise ValueError('QSO denominator')
        if known['n']>=10:
            expected=[*known['median'],known['p'][1],*[v[0][0] for v in known['E0']['axis']]]
            np.testing.assert_allclose(params[1:],expected,rtol=1.e-9,atol=1.e-8)
            out.append([lo,*params])
        else:out.append([lo,params[0]])
    return dict(n=n,confirmed=panel,columns='r_lower N E N_axis P68 count_1sigma_E count_1sigma_N',bins=out)

def check(b,first=True):
    """No persisted view or stale connection. Optionally cross-check official partition 00."""
    d=Path(b)/'v2.23'
    receipt=read_summary(d/'quality_join.json')
    summary=read_summary(d/'quality_qso.json')
    if summary['inputs']!=receipt['inputs']:raise ValueError('QSO input changed')
    raw=verify(d/'private_quality_frozen.parquet',receipt['sha'])
    valid=verify(Path(b)/'v2.12/private_result.parquet',receipt['inputs']['identities'])
    index=read_summary(Path(verify(d/'receipts/index.json',receipt['inputs']['index_signature'])))
    with duckdb.connect() as db:
        db.execute(f"set threads={min(8,int(os.environ.get('NCPU',8)))};set memory_limit='8GB'")
        db.read_parquet(raw).create_view('frozen')
        db.read_parquet(valid).project('physical_id').create_view('confirmation')
        out=derive(db,summary['data'])
        if first:
            part=verify(d/'index/00.parquet',index['parts'][0]['sha'])
            db.read_parquet(part).create_view('part')
            n,bad=db.sql("""select count(*),count_if(i.pm_e is distinct from c.pm_e or
                     i.pm_n is distinct from c.pm_n or i.r is distinct from c.r or
                     i.ve is distinct from c.ve or i.vn is distinct from c.vn or
                     i.mode is distinct from 'joint_multi_epoch' or i.scan_zone is distinct from 3)
                     from part i join (select * from cold where has_id) c using(physical_id)""").fetchone()
            if not n or bad:raise ValueError('QSO partition mismatch')
            out['verified_in_first']=n
    return out

