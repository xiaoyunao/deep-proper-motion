"""The only v2.12 entry. Resolve owner and amendment identities before joining narrow fitted states."""
import os
from pathlib import Path
from .final_release_v211 import open_master as previous
from .io import digest,read_summary,save_json

REVISED=['ra_deg','dec_deg','pm_e','pm_n','cov4','sdss_var','nsc_var','floor_var','shared_reference_var',
         'dominant_group','maximum_group_leverage','reduced_mahalanobis','scan_zone']
BASE='260481e9ed648ca3636ac8a3a963deef90e4b1c5b438708e05bfa5c8b5152857'

def connect(b,receipt):
    w=b/'v2.12'
    prod=w/'production'
    assert receipt['parent']==BASE==digest(b/'v2.11/release.json')
    for f,s in receipt['inputs'].items():
        assert digest(w/f)==s
    files=read_summary(prod/'private_state_manifest.json')['files']
    paths=[str(prod/'delta'/n) for n in files]
    db=previous(b)
    db.execute('ALTER VIEW master RENAME TO parent_211')
    db.read_parquet(paths,union_by_name=True).create_view('state212')
    db.register('components212',__import__('pandas').DataFrame(read_summary(prod/'reference.json')['components'])[['component','sha']])
    changes={k:'s.'+k for k in REVISED}
    changes.update(pmra='s.pm_e',pmdec='s.pm_n',main_sky='s.scan_zone=3',
         main_joint="s.scan_zone=3 AND starts_with(p.mode,'joint')",
         registered_position='(s.scan_zone & 1)>0',sdss_scan='(s.scan_zone & 2)>0',
         outside_registered_epoch='(s.scan_zone & 1)=0',reference_model_sha='r.sha')
    replace=', '.join(f'case when p.status=\'finite\' then {v} else p.{k} end as {k}' for k,v in changes.items())
    sha=receipt['inputs']['lock.json']
    graph=receipt['inputs']['production/reference.json']
    db.execute(f"""CREATE TEMP VIEW master AS SELECT p.* REPLACE ({replace},
       '2.12' AS catalogue_version,'J' AS adopted_position_model,'{sha}' AS adopted_model_sha,
       coalesce(s.n_k>0,false) AS extra_dcr_applied,
       CASE WHEN s.physical_id IS NULL THEN 'no_solution'
            WHEN s.n_core=0 THEN 'no_core_band' WHEN s.n_k=0 THEN 'no_direct_dcr'
            WHEN s.n_k<s.n_core THEN 'partial' ELSE 'all_core' END AS chromatic_support),
       p.source_checkpoint_sha AS original_membership_sha,'{graph}' AS calibrated_frame_sha,
       coalesce(s.cov_roundoff,false) AS covariance_roundoff,
       s.component AS reference_component,s.photometric_var,s.direct_coefficient_var,s.reference_coefficient_cross,
       s.n_core,s.n_k,s.n_l,s.n_m,s.colour_support,s.mag_support,s.pointlike AS response_pointlike,s.obs_gi
       FROM parent_211 p LEFT JOIN state212 s ON p.physical_id=s.physical_id
       LEFT JOIN components212 r ON s.component=r.component""")
    return db

def open_master(base):
    b=Path(base)
    return connect(b,read_summary(b/'v2.12/release.json'))

def release(b):
    w=b/'v2.12'
    receipt=dict(parent=BASE,version='2.12',adopted='J',query='deep_pm.unified_release_v212.open_master',
       inputs={p:digest(w/p) for p in ['production/reference.json','production/private_state_manifest.json',
        'production/private_owners.json','lock.json','adoption.json','summary.json','applied.json',
        'external.json','sky.json','pairs.json','variance.json','support.json','maps.json','gmaps.json','directions_final.json','stellar.json','production/cost.json']})
    with connect(b,receipt) as db:
        db.execute("set threads=36")
        db.execute("SET memory_limit='300GB'")
        db.execute("set temp_directory=?",[os.environ['TMPDIR']])
        row=db.sql("""select count(*),count(*) filter(where status='finite'),count(*) filter(where key_id<0),
            count(*) filter(where pm_e is distinct from pmra or pm_n is distinct from pmdec or
             (status='finite' and (reference_component is null or reference_model_sha is null or
                pmra is null or not isfinite(pmra+pmdec) or reference_epoch<>2015.5))
             or (status<>'finite' and reference_component is not null)) from master""").fetchone()
        assert row==(902921192,518647598,258785,0),row
        receipt.update(rows=row[0],finite=row[1],motion=row[2],bad=row[3])
    save_json(w/'release.json',receipt)
if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    release(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
