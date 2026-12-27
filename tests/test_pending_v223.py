"""Synthetic archive fixtures. No Slurm, real candidate, or removal calls."""
import gzip
import io
import json
import os
from pathlib import Path

import pytest

from deep_pm import pending_v223 as p


def encode(text,time):
    buffer=io.BytesIO()
    with gzip.GzipFile(p.PART,'wb',fileobj=buffer,mtime=time) as f:
        f.write(text)
    return buffer.getvalue()


def test_equivalence_ignores_only_timestamp(tmp_path):
    data=os.urandom(173000)
    early=tmp_path/p.PART
    adopted=tmp_path/p.MEMBERS
    old=encode(data,100)
    adopted.write_bytes(encode(data,200))
    early.write_bytes(old)
    assert p.compare_member_stream(early,adopted,False)['decoded_prefix']==len(data)
    early.write_bytes(old[:90000])
    assert not p.compare_member_stream(early,adopted,True)['complete']
    for other,partial in [(old[:90000],False),(old[:90000]+b'x',True),
                          (b'',True),(old+b'x',True),(old[:8]+b'X'+old[9:],False)]:
        early.write_bytes(other)
        with pytest.raises(p.guard.Refused):
            p.compare_member_stream(early,adopted,partial)


def test_accepted_bindings_and_roles():
    root=Path(__file__).resolve().parents[1]
    folder=root/'results/summary'
    f=folder/'v22_final_stage_binding_summary.json'
    assert p.gate.sha(f)==p.BOUND
    z=p.gate.read(f)
    for role in ['catalogue/v22_catalogue_ownership_summary.json',
                 'continuity/v22_global_member_continuity_summary.json']:
        assert p.gate.sha(folder/Path(role).name)==z['scientific_output_sha256'][role]
    assert z['source_implementation_sha256']==p.WRITER
    for rel in [p.ATTEMPT+'/c/'+p.TICKET,p.ATTEMPT+'/c/../claims.parquet',p.INDEX+'/c/old.parquet',
                p.ATTEMPT+'/c/'+p.PART,p.ATTEMPT+'/'+p.CORE+'/'+p.MEMBERS,p.ATTEMPT+'/c/*.parquet']:
        with pytest.raises(p.guard.Refused):
            p.target(rel)
    assert p.target(p.ATTEMPT+'/'+p.CORE+'/'+p.PART)==(p.CORE,p.PART)


def ledger():
    roles=dict(incident='103',accepted='125')
    text="""103|index|CANCELLED by owner|200|490|0:0
103.1|bash|OUT_OF_MEMORY|260|350|0:125
103.3|bash|CANCELLED by owner|371|485|0:9
125|accept|COMPLETED|510|550|0:0"""
    return roles,text


def test_exact_step_and_terminal_required():
    roles,raw=ledger()
    steps=p.terminal_rows(raw,roles)
    run=dict(roles=roles,records=steps)
    assert p.origin(run,330*10**9)=='103.1'
    assert p.origin(run,420*10**9)=='103.3'
    with pytest.raises(p.guard.Refused):
        p.origin(run,363*10**9)
    for bad in [raw.replace('COMPLETED','RUNNING'),raw.replace('103.1','103.2'),
                raw.replace('|371|','|340|'),raw.replace('0:0','1:0')]:
        with pytest.raises(p.guard.Refused):
            p.terminal_rows(bad,roles)


def test_only_identical_siblings_qualify(tmp_path):
    b=tmp_path.resolve()
    key='a_01_04'
    old=b/p.ATTEMPT/key
    live=b/p.INDEX/key
    src=b/'v2.2/sources'/key
    for folder in [old,live,src]:
        folder.mkdir(parents=True)
    raw=src/'private_standard_motion.json.gz'
    raw.write_bytes(b'test-source')
    summary=src/'v22_source_core_summary.json'
    p.gate.write(summary,dict(private_output_sha256={raw.name:p.gate.sha(raw)}))
    for name in p.PARQUET:
        (old/name).write_bytes(b'earlier')
        (live/name).write_bytes(b'earlier' if name!='claims.parquet' else b'later')
    for i,folder in enumerate([old,live]):
        (folder/p.MEMBERS).write_bytes(encode(b'example',i+1))
        ticket=dict(plan_sha256='plan',source_summary_sha256=p.gate.sha(summary),old_sha256='legacy',
                    implementation_sha256=p.NEW_IMPL if i else p.OLD_IMPL)
        if i:ticket['new_science_sha256']=p.gate.sha(raw)
        files={f.name:p.gate.sha(f) for f in folder.iterdir()}
        p.gate.write(folder/p.TICKET,dict(files=files,ticket=ticket,core=key,origin_science=3,
                      inside_union=2,transferred=1,exterior=1,old_retained=3))
    records={}
    for f in old.iterdir():
        os.utime(f,(300,300))
        s=f.stat()
        records[str(f.relative_to(b))]=[s.st_mode,s.st_uid,s.st_dev,s.st_ino,1,s.st_size,
                                       s.st_blocks*512,s.st_mtime_ns,s.st_ctime_ns,None,None]
    roles,raw=ledger()
    run=dict(roles=roles,records=p.terminal_rows(raw,roles))
    anchors='plan',{key:p.gate.sha(live/p.TICKET)}
    group=key,{f.name:p.guard.identity(f.stat()) for f in old.iterdir()}
    ok,bad,signed=p.qualify(b,run,anchors,records,group)
    assert {p.target(x)[1] for x in ok}=={'science.parquet','old.parquet',p.MEMBERS}
    assert {p.target(x)[1] for x in bad}=={'claims.parquet'}
    assert str(old/p.TICKET) in signed and str(live/p.TICKET) in signed
    with pytest.raises(p.guard.Refused):
        p.guard_aliases(b,ok,{old})
    p.guard_aliases(b,ok,{live,old/p.TICKET})
    (live/'science.parquet').write_bytes(b'changed after signing')
    assert not p.qualify(b,run,anchors,records,group)[0]
