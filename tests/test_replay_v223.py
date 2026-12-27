"""Synthetic conditional read and independent syscall-trace examples only."""
import json
import os
from pathlib import Path
import subprocess
import sys
import pytest
from deep_pm import accept_replay_v223 as m


def paths(b,negative=False):
    case=dict(root=str(b),runtime=[],tmp=str(b/'tmp'),denied=[str(b/'excluded')],
              retained=[str(b/k) for k in m.REQUIRED])
    return m.ReadMap(case,negative),b/'readmap.json',case


def trace(path,pid=3487):
    return f'{pid} openat(AT_FDCWD, "{path}", O_RDONLY|O_CLOEXEC) = 5<{path}>\n'


def test_trace_requires_both_positive_and_negative_and_real_reads(tmp_path):
    b=tmp_path.resolve()
    reg,control,_=paths(b)
    ok=[trace(b/f) for f in m.REQUIRED]
    assert len(m.inspect_trace(ok,reg,control))==len(m.REQUIRED)
    for extra in [trace(b/'excluded/test'),trace(b/'unapproved'),
                  trace(b/m.NEEDED).replace('O_RDONLY','O_RDWR'),
                  '341 openat(AT_FDCWD, "unknown", O_RDONLY) = 5',
                  '341 openat(AT_FDCWD, "unknown", O_RDONLY <unfinished ...>']:
        with pytest.raises(m.guard.Refused):
            m.inspect_trace(ok+[extra],reg,control)
    with pytest.raises(m.guard.Refused):
        m.inspect_trace(ok[:-1],reg,control)
    first=ok[0].split(' = ')
    split=[first[0]+' <unfinished ...>\n','3487 <... openat resumed> = '+first[1]]
    denied='1388 openat(AT_FDCWD, "/unseen", O_RDONLY) = -1 ENOENT (Not found)'
    assert len(m.inspect_trace(split+ok[1:]+[denied],reg,control))==len(ok)
    negative,_,_=paths(b,True)
    assert len(m.inspect_trace([ok[0]],negative,control))==1
    with pytest.raises(m.guard.Refused):
        m.inspect_trace(ok,negative,control)


def test_explicit_map_in_fresh_process(tmp_path):
    b=tmp_path.resolve()
    reg,control,case=paths(b)
    for p in [m.NEEDED,m.ENTRY,'excluded/private','unknown']:
        x=b/p
        x.parent.mkdir(parents=True,exist_ok=True)
        x.write_text('synthetic')
    control.write_text(json.dumps(case))
    (b/'alias').symlink_to(b/'excluded/private')
    child="""
import sys,json
from pathlib import Path
from deep_pm.accept_replay_v223 import ReadMap,NEEDED,ENTRY
b=Path(sys.argv[1])
m=ReadMap(json.loads((b/'readmap.json').read_text()),sys.argv[2]=='negative')
sys.addaudithook(m.hook)
m.started=True
assert (b/ENTRY).read_text()=='synthetic'
for path in (b/'alias',b/'excluded/private',b/'unknown'):
    try:path.read_bytes()
    except FileNotFoundError:pass
    else:raise AssertionError(path)
try:(b/ENTRY).write_text('overwritten')
except PermissionError:pass
else:raise AssertionError('unsafe write')
assert (b/NEEDED).read_text()=='synthetic'
"""
    for status in ['positive','negative']:
        p=subprocess.run([sys.executable,'-B','-c',child,str(b),status],text=True,capture_output=True)
        assert (p.returncode==0)==(status=='positive'),p.stderr
        assert ('REQUIRED_RELEASE_OPEN_DENIED' in p.stderr)==(status=='negative')
        assert (b/m.ENTRY).read_text()=='synthetic'
