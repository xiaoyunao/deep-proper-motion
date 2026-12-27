"""No Slurm calls and no cleanup here. Exact tests only on private fixtures."""
import gzip
import json
from pathlib import Path

import duckdb
import pytest
from deep_pm import accept_storage_v223 as s

def test_members_and_alias_rejection(tmp_path):
    b=tmp_path.resolve()
    p=b/s.KEYS
    p.mkdir(parents=True)
    for i in range(32):
        d=p/f'part={i}'
        d.mkdir()
        f=d/'data_0.parquet'
        f.write_bytes(b'synthetic test')
    assert len(s.inspect_names(b))==32
    for name in [b,b.parent,p,p.parent,p/'part=0',f]:
        with pytest.raises(s.guard.Refused):
            s.no_alias(name,b)
    s.no_alias(b/'v2.23/keymap.json',b)
    (p/'part=12/data_1.parquet').symlink_to(f)
    with pytest.raises(s.guard.Refused):
        s.inspect_names(b)


def test_ledger_guard(tmp_path):
    job='123'
    txt='123|dpm223-storage|RUNNING|/temp'
    assert s.only_self(txt,job)
    for text in ('',txt+'\n'+txt,txt.replace('RUNNING','PENDING'),
                  txt.replace('123','321'),txt.replace('storage','other')):
        with pytest.raises(s.guard.Refused):
            s.only_self(text,job)
    t=tmp_path.resolve()
    (t/'private_jobs.txt').write_text('122 project interactive 10 16 index\n123 project interactive 10 16 storage A\n')
    (t/'123.acct').write_text('122|dpm223-index|COMPLETED|0\n')
    assert s.terminal(t,job)
    (t/'123.acct').write_text('122|dpm223-index|RUNNING|0\n')
    with pytest.raises(s.guard.Refused):
        s.terminal(t,job)


def test_inventory_and_independent_seals(tmp_path):
    f=tmp_path/'spec.jsonl.gz'
    row=['v2.8/spill/tmp',33152,1,1,2,1,12,512,1,1,None,None,'candidate_only']
    row[0]='v2.8/temp/duckdb_temp_storage-0.tmp'
    with gzip.open(f,'wt') as writer:
        writer.write(json.dumps(row)+'\n')
    table=s.inventory_part(f)
    assert table['n']==1 and table['investigate'][0][3]==512
    doc=tmp_path.resolve()/'A.json'
    s.sealed(doc,table)
    assert s.record(doc)['sha']==table['sha']
    z=s.read(doc)
    z['body']['n']+=1
    doc.write_text(json.dumps(z))
    with pytest.raises(s.guard.Refused):
        s.record(doc)


def test_reconstructed_projection(tmp_path,monkeypatch):
    b=tmp_path.resolve()
    monkeypatch.setenv('NCPU','1')
    monkeypatch.setenv('TMPDIR',str(b))
    old=b/'v2.7/main-production'
    (old/'closure').mkdir(parents=True)
    for p in ('v2.9','v2.12','v2.23'):
        (b/p).mkdir()
    s.write(old/'master_catalogue.json',{'simulated':True})
    s.write(b/'v2.9/release.json',dict(parent_manifest=s.sha(old/'master_catalogue.json')))
    s.write(b/'v2.12/release.json',dict(simulated=True))
    monkeypatch.setattr(s,'RELEASE',s.sha(b/'v2.12/release.json'))
    db_path=old/'closure/master.duckdb'
    with duckdb.connect(str(db_path)) as db:
        db.execute("""create table picked as select 'id'||i as physical_id, 'site'||i as origin,
                        17+i*100003 as key_id from range(10000) q(i)""")
        db.execute("copy (select *,hash(origin)%32 as part from picked) to '"+
                   str(b/s.KEYS)+"' (format parquet,partition_by(part))")
    names=s.inspect_names(b)
    proof=s.source_check(b,names)
    assert sum(proof['rows'])==proof['sample_size']==10000
    with duckdb.connect(str(db_path)) as db:
        db.execute("update picked set physical_id='wrong' where key_id=17")
    with pytest.raises(s.guard.Refused):
        s.source_check(b,names)
