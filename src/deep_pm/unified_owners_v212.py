"""Index only resolved physical identities. Reuse the C0 membership and paired controls."""
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import duckdb
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from .io import read_summary,digest,save_json
from .alias_closure_v25 import literal
from .unified_sample_v212 import BASE

def run(b):
    root=b/'v2.12/production'
    assert read_summary(b/'v2.12/adoption.json')['adopt']
    out=root/'owners'
    out.mkdir(exist_ok=True)
    x=b/'v2.9'
    assert digest(x/'release.json')==BASE
    dbfile=x/'adopted/v2.8/adoption/amendments.duckdb'
    assert digest(dbfile)==read_summary(x/'release.json')['amendment_database']
    arc=b/'v2.7/main-production/closure/science-readback'
    keys=read_summary(arc/'key_partitions.json')
    reg=b/'v2.4/joint/registration/private_full_coordinate_plan.json'
    cost=x/'private_null_cost.json'
    assert digest(cost)==read_summary(x/'power.json')['cost_sha']
    assert digest(reg)==read_summary(cost)['baseline']
    parts=dict(read_summary(cost)['bytes_by_origin'])
    ticket=[BASE,digest(arc/'key_partitions.json'),digest(cost),digest(Path(__file__))]
    totals={}
    with duckdb.connect() as db:
        db.execute("set threads=32")
        db.execute("set memory_limit='180GB'")
        db.execute("SET temp_directory=?",[os.environ['TMPDIR']])
        db.execute(f"ATTACH {literal(dbfile)} AS changed (READ_ONLY)")
        amend=db.sql("select physical_id,fit_ids,r,magnitude_error_median,reference_used,holdout_reference,pm_e,pm_n,reference_model_sha from changed.additions").df()
        assert len(amend)==258785 and amend.physical_id.is_unique
        amend.to_parquet(root/'private_motion.parquet',index=False)
        db.execute('create temp table excluded as select distinct previous_id as physical_id from changed.aliases')
        for k in range(32):
            ks=[(arc/p,v) for p,v in keys.items() if f'/bucket={k}/' in p]
            rec=root/f'owners-{k}.json'
            if rec.exists():
                r=read_summary(rec)
                assert r['ticket']==ticket
                totals.update(r['origins'])
                continue
            with ThreadPoolExecutor(6) as pool:
                assert all(pool.map(lambda z:digest(z[0])==z[1],ks))
            db.read_parquet([str(p) for p,v in ks]).create_view('keysets',replace=True)
            origins={}
            for chunk in db.execute('''select origin,physical_id,reference_used,holdout_reference from keysets
                      anti join excluded using(physical_id) order by origin''').fetch_record_batch(2000000):
                import pyarrow as pa
                ids=chunk.column(0).dictionary_encode()
                idx=ids.indices.to_numpy()
                bounds=np.r_[0,1+np.flatnonzero(np.diff(idx)),len(chunk)]
                for a,c in zip(bounds[:-1],bounds[1:]):
                    if a>=c:continue
                    name=ids[int(a)].as_py()
                    t=pa.Table.from_batches([chunk.slice(int(a),int(c-a))]).drop(['origin'])
                    file=out/(name+'.parquet')
                    if name in origins:t=pa.concat_tables([pq.read_table(file),t])
                    pq.write_table(t,file,compression='zstd')
                    origins[name]=[len(t),digest(file),parts[name]]
            save_json(rec,dict(ticket=ticket,origins=origins))
            assert not set(totals)&set(origins)
            totals.update(origins)
            print('owners',k,len(totals),flush=True)
    assert sum(i[0] for i in totals.values())+len(amend)==902921192
    save_json(root/'private_owners.json',dict(ticket=ticket,origins=totals,motion=digest(root/'private_motion.parquet'),
        empty=sorted(set(parts)-set(totals)),rows=902921192))

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
