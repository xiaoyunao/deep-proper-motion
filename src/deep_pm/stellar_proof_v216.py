"""Small read-only J query on signed component/owner partitions, without a full join."""
from pathlib import Path
import os
import numpy as np
import duckdb
from .io import digest,read_summary,save_json
from .stellar_inventory_v213 import BASE,B
D=B/'v2.16'

def run():
    assert os.environ.get('SLURM_JOB_ID')
    p=B/'v2.12'
    r=p/'release.json'
    assert digest(r)==BASE
    note=read_summary(r)
    for f,sha in note['inputs'].items():
        assert digest(p/f)==sha
    w=p/'production'
    q=read_summary(w/'private_owners.json')
    checks=[]
    with duckdb.connect() as db:
        db.execute('set threads=4')
        for n in sorted(read_summary(D/'new/private_selection.json')['entries'])[::20]:
            b=w/'delta'/(n+'.parquet')
            a=w/'owners'/b.name
            z=B/'v2.7/main-production/origins'/b.name
            assert digest(a)==q['origins'][n][1]
            assert digest(b)==read_summary(b.with_suffix('.json'))['sha']
            assert digest(z)==read_summary(z.with_suffix('.json'))[z.name]
            row=db.execute("""select count(*),count(distinct physical_id),
                count(*) filter(where isfinite(d.pm_e+d.pm_n) and len(d.cov4)=16
                      and d.cov4[6]>0 and d.cov4[16]>0 and len(t.fit_ids)>=2)
                from read_parquet(?) t join read_parquet(?) using(physical_id)
                join read_parquet(?) d using(physical_id) where t.status='finite'""",
                [str(z),str(a),str(b)]).fetchone()
            assert row[0]==row[1]==row[2] and row[0]>0,row
            checks.append(row)
    save_json(D/'proof.json',dict(sha=BASE,receipts=len(note['inputs']),owner_checks=checks,release_rows=note['rows'],
        finite=note['finite'],motion=note['motion'],signatures=len(note['inputs'])))
    print('J verification',checks,flush=True)
if __name__=='__main__':run()
