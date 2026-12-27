"""Provenance and archive checks on a synthetic ledger. No remote work."""
import json
from pathlib import Path
import pytest
from deep_pm import spillsafe_v223 as s


def test_archived_incident_and_replacements():
    root=Path(__file__).resolve().parents[1]
    results=root/'results/summary'
    rows=[]
    for interval,sha in s.COMPLETION.items():
        f=results/('v25_member_links_'+interval+'_summary.json')
        assert s.gate.sha(f)==sha
        a=s.gate.read(f)
        assert a['closure_sha256']==s.CLOSURE
        assert a['registration_sha256']==s.PLAN and a['linked_measurements']==a['all_claimed_measurements']
        rows.append(a)
    assert sum(t['cores'] for t in rows)==18110
    assert sum(t['linked_measurements'] for t in rows)==1661268943
    assert sum(t['evidence_rows'] for t in rows)==273868506
    assert s.gate.sha(results/'v25_alias_link_closure_summary.json')==s.FINISH


def test_never_touch_checkout_and_nonspill(tmp_path):
    b=tmp_path.resolve()
    target=b/s.REL
    target.parent.mkdir(parents=True)
    target.write_bytes(b'test')
    for p in (target,target.parent,b/s.CHECKOUT,b,b.parent):
        with pytest.raises(s.guard.Refused):
            s.clear_alias(p,b)
    s.clear_alias(b/s.CHECKOUT/'scripts/v25-worker.sh',b)
    with pytest.raises(s.guard.Refused):
        s.target(b)
    p=s.guard.plan(b,[s.REL])
    s.verify_plan(b,p)
    changed=b/s.TMP/'duckdb_temp_storage-1.tmp'
    changed.write_bytes(b'test')
    with pytest.raises(s.guard.Refused):
        s.verify_plan(b,s.guard.plan(b,[str(changed.relative_to(b))]))
    target.write_bytes(b'test2')
    with pytest.raises(s.guard.Refused):
        s.verify_plan(b,p)


ROLES=dict(precursor="11",writer="12",replacements=["13","14","15","16","17"])


def accounting():
    jobs=['11|dpm25-members-r0|FAILED|0|10658|10810|sbatch '+s.CHECKOUT+
          ' member_links_v25 --start 0 --stop 4528',
          '12|dpm25-members-r1|FAILED|0|10881|10935|sbatch '+s.CHECKOUT+
          ' member_links_v25 --start 4528 --stop 9056']
    for i in ROLES['replacements']:
        jobs.append(i+'|job|COMPLETED|0|12000|14000|command')
    return '\n'.join(jobs)


def test_known_writer_and_closed_replacement_required():
    old=accounting()
    epoch=10931
    assert len(s.provenance(old,epoch,ROLES))==7
    for change in [old.replace('11','27'),old.replace(s.CHECKOUT,'other checkout'),
                   old.replace('FAILED','RUNNING'),old.replace('COMPLETED','FAILED'),
                   old.replace('10935','10930'),old.replace('FAILED|0','FAILED|2'),
                   old.replace('15','55'),old.replace('member_links_v25','other'),
                   old+'\n'+old.splitlines()[1]]:
        with pytest.raises(s.guard.Refused):
            s.provenance(change,epoch,ROLES)
    with pytest.raises(s.guard.Refused):
        s.provenance(old,10700,ROLES)


def test_terminal_logs_and_accounting(tmp_path):
    b=tmp_path.resolve()
    d=b/'v2.23'
    d.mkdir()
    (d/'private_oldjobs.json').write_text(json.dumps(ROLES))
    (d/'278.oldacct').write_text(accounting())
    (d/'278.acct').write_text('200|dpm223-index|COMPLETED|0\n')
    (d/'private_jobs.txt').write_text('200 user index\n278 user storage spill\n')
    p=b/'v2.5'
    (p/'logs').mkdir(parents=True)
    (p/'private_allocations.txt').write_text('11\n12\n')
    (p/'logs/dpm25-members-r0-11.log').write_text('IOException: .tmp/duckdb_temp_storage-0.tmp')
    z=p/'logs/dpm25-members-r1-12.log'
    z.write_text(s.CHECKOUT+'/src/deep_pm/member_links_v25.py\nerror')
    assert len(s.terminal(b,'278',10931)['logs'])==2
    z.write_text('error, unrelated checkout')
    with pytest.raises(s.guard.Refused):
        s.terminal(b,'278',10931)
