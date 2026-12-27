"""Read native visits in signed order and replay stored conflict ledgers. No fits."""
import os
from pathlib import Path
import pandas as pd
import numpy as np

from .accept_index_v223 import save
from .catalogue_v223 import AMEND, J, Catalogue, read_summary, digest, literal
from .production_targets_v27 import DETECTION_COLUMNS, physical_groups
from .chromatic_visits_v29 import native
from .unified_trial_v27 import raw_errors


def ordered(t,frame):
    ids=list(t.fit_ids)
    assert len(ids)==len(set(ids)) and frame.detection_id.is_unique
    f=frame.set_index("detection_id").loc[ids].reset_index()
    assert (f.time_scale=="TT").all() and np.isfinite(
        f[['ra_deg','dec_deg','observation_time','sigma_east_mas','sigma_north_mas']]).all().all()
    assert (f[['sigma_east_mas','sigma_north_mas']]>0).all().all()
    g=physical_groups(f,{})[0]
    assert list(g)==list(t.groups)
    f["physical_id"]=t.physical_id
    f["member_index"]=np.arange(len(f))
    f["physical_group"]=g
    return f


def visits(cat,rows):
    """Supply small, already expanded, finite rows returned by Catalogue.details."""
    reg={v['core']:v for v in read_summary(cat.b/'v2.4/joint/registration/private_full_coordinate_plan.json')['cores']}
    if not (0<len(rows)<=32 and rows.status.eq('finite').all() and rows.physical_id.is_unique):
        raise ValueError('one to 32 distinct finite solutions required')
    out=[]
    for t in rows.itertuples():
        ids=set(t.fit_ids)
        if t.key_id>=0:
            e=reg[t.origin]
            f=native(Path(e['source']),e,ids,indexed=True)[list(DETECTION_COLUMNS)].copy()
        else:
            # Keep both historical native stores and the same tie-break as v2.12 load_motion.
            db=cat.db
            db.register('visit_ids',pd.DataFrame(dict(detection_id=sorted(ids))))
            paths=[str(cat.b/z/'native/*.parquet') for z in ('v2.8/adoption',AMEND)]
            db.read_parquet(paths,union_by_name=True).create_view('visitreplay',replace=True)
            columns=','.join('v.'+k for k in DETECTION_COLUMNS)
            f=db.sql(f"""select distinct on(detection_id) {columns},v.origin from visitreplay v
                semi join visit_ids using(detection_id) order by detection_id,v.origin""").df()
            for origin,g in f.groupby('origin'):
                y=g.copy()
                raw_errors(y,Path(reg[origin]['source']))
                for k in ('sigma_east_mas','sigma_north_mas'):f.loc[g.index,k]=y[k]
            del f['origin']
        out.append(ordered(t,f))
    v=pd.concat(out,ignore_index=True)
    # The historical CSV decoder emits numeric flags on ordinary inputs,
    # while the motion native archive stores text. Preserve both with an
    # explicit type tag for lossless, re-readable private extracts.
    v['flag_type']=v.quality_flags.map(lambda x:type(x).__name__)
    v['quality_flags']=v.quality_flags.map(lambda x:repr(x) if not isinstance(x,str) else x)
    assert v.detection_id.is_unique
    return v


def replay(cat):
    d=cat.b/'v2.23'
    db=cat.db
    path=cat.b/'v2.7/main-production/closure/master.duckdb'
    db.execute(f"attach {literal(path)} as parents (read_only)")
    db.execute(f"attach {literal(cat.b/AMEND/'amendments.duckdb')} as updates (read_only)")
    # Every original repeated member appears in at least one of these three tables.
    db.execute("""create temp table competing223 as
        select key_id from parents.very_dense union select key_id from parents.repeated_within_claim
        union select left_id from parents.claim_overlap union select right_id from parents.claim_overlap""")
    db.execute("""create temp table retained223 as select key_id from quality semi join competing223 using(key_id)""")
    base=db.sql("""select (select count(*) from parents.conflict_buckets),
        (select count(*) from parents.accepted_ids),(select count(*) from parents.claim_overlap),
        (select count(*) from parents.very_dense semi join retained223 using(key_id)),
        (select count(*) from parents.repeated_within_claim semi join retained223 using(key_id)),
        (select count(*) from parents.claim_overlap semi join retained223 l on l.key_id=left_id
         semi join retained223 r on r.key_id=right_id)""").fetchone()
    assert base[0]>0 and base[3:]==(0,0,0),base
    change=db.sql("""with r as (select physical_id,unnest(ids) as id from updates.additions)
        select count(*),count(distinct id),(select count(*) from updates.aliases),
            (select count(*) from updates.additions) from r""").fetchone()
    assert change[0]==change[1] and base[1]-change[2]+change[3]==cat.meta['counts'][0],(base,change)
    print('physical check',base,change,flush=True)
    a=pd.read_parquet(d/'private_examples.parquet')
    targets=pd.concat([a[a.high_quality & (a.key_id>=0)].head(1),a[a.key_id<0].head(1),
                       a[a.edge & a.primary_sample].head(1),a[a['mode']=='joint_two_epoch'].head(1)]).drop_duplicates('physical_id')
    assert targets.high_quality.any() and targets.edge.any() and (targets.key_id<0).any()
    from time import monotonic
    stamp=monotonic()
    identifier=targets[targets.high_quality].physical_id.iloc[0]
    pick=cat.query('joint',physical_id=identifier,require=127).df()
    assert len(pick)==1 and pick.high_quality.all() and pick.physical_id.iloc[0]==identifier
    print('masked retrieval seconds',monotonic()-stamp,flush=True)
    stamp=monotonic()
    wrap=cat.query('stars',bounds=(359.9,.1,-.12,.12)).order('physical_id').df()
    expected=pd.read_parquet(d/'private_wrap.parquet')
    pd.testing.assert_frame_equal(wrap,expected[expected.high_quality].reset_index(drop=True),
                                  check_dtype=False,check_exact=True)
    print('box retrieval seconds',monotonic()-stamp,flush=True)
    v=visits(cat,targets)
    path=d/'private_native_sample.parquet'
    if not path.exists():v.to_parquet(path,index=False)
    pd.testing.assert_frame_equal(pd.read_parquet(path),v,check_exact=True)
    proof=dict(reviewed_buckets=base[0],parent=base[1],claim_pairs=base[2],unresolved=list(base[3:]),
               amended_members=change[0],unique_amended_members=change[1],replaced=change[2],added=change[3],
               mask_check=len(pick),box=len(wrap),sample=int(len(targets)),measured=int(len(v)),archive=digest(path),entry=digest(d/'release.json'))
    ticket=d/'receipts/native.json'
    if not ticket.exists():save(ticket,proof)
    assert read_summary(ticket)==proof
    print('NATIVE_OK',proof,flush=True)


if __name__=='__main__':
    assert __debug__ and os.getenv('SLURM_JOB_ID')
    with Catalogue(Path(os.environ['PSCRATCH'])/'deep-proper-motion/v2.23/release.json') as c:
        replay(c)
