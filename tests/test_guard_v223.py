"""Exercise the final gate strictly in new, private synthetic fixtures."""
import copy
import fcntl
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest
from deep_pm import accept_guard_v223 as guard


@pytest.fixture()
def fixture(tmp_path):
    tmp=tmp_path.resolve()
    root=tmp/'synthetic'
    (root/'group').mkdir(mode=0o700,parents=True)
    (root/'group'/'target').write_bytes(b'unique synthetic test')
    retained=tmp/'retained'
    retained.mkdir(mode=0o700)
    (retained/'evidence').write_bytes((root/'group'/'target').read_bytes())
    meta=guard.plan(root,['group/target'])
    (tmp/'synthetic-inventory.json').write_bytes(guard.encoded(meta))
    return root


def receipts(root,p):
    tmp=root.parent
    # All synthetic content is recoverable; deliberately omit the candidate from
    # a fresh-process positive check, and hide its required evidence as a negative.
    digest=sha256(b'unique synthetic test').hexdigest()
    a=guard.receipt('A',p,'generated test and equal retained payload',
        dict(retained=digest,source=guard.GUARD))
    cmd=[sys.executable,'-I','-c',
         "import hashlib,sys,pathlib; print(hashlib.sha256(pathlib.Path(sys.argv[1]).read_bytes()).hexdigest())"]
    assert subprocess.run(cmd+['hidden'],cwd=tmp/'retained',capture_output=True).returncode!=0
    assert subprocess.check_output(cmd+['evidence'],cwd=tmp/'retained').decode().strip()==digest
    b=guard.receipt('B',p,'independent fixture read',dict(hidden='blocked',positive=digest))
    assert guard.plan(root,[t['rel'] for t in p['items']])==p
    c=guard.receipt('C',p,'new synthetic workspace, no active writer',dict(pid=os.getpid(),objects=guard.seal(p)))
    (tmp/(guard.seal(p)+'.json')).write_bytes(guard.encoded([p,a,b,c]))
    return [a,b,c]


def gate(root):
    p=guard.plan(root,['group/target'])
    checks=receipts(root,p)
    opts=dict(active=False,protected=set(),journal=root.parent/'trial.jsonl')
    dry=guard.run(root,p,checks,**opts)
    assert (root/'group/target').is_file()
    assert not opts['journal'].exists()
    return p,checks,opts,dry


def test_default_read_only_positive_and_no_replay(fixture):
    p,c,opts,dry=gate(fixture)
    assert dry['logical']==len(b'unique synthetic test') and dry['dry_run']
    assert not guard.run(fixture,p,c,execute=True,dry=dry,**opts)['dry_run']
    assert not (fixture/'group/target').exists()
    assert (fixture.parent/'retained/evidence').is_file()
    log=[json.loads(x) for x in opts['journal'].read_text().splitlines()]
    assert [x['state'] for x in log]==['begin','intent','removed','complete']
    assert log[0]['batch']==guard.seal(p)
    with pytest.raises(guard.Refused,match='consumed'):
        guard.run(fixture,p,c,execute=True,dry=dry,**opts)


def test_directory_only_when_empty(fixture):
    with pytest.raises(guard.Refused):
        guard.plan(fixture,['group'])
    (fixture/'empty').mkdir()
    p=guard.plan(fixture,['empty'])
    c=receipts(fixture,p)
    opts=dict(active=False,protected=set(),journal=fixture.parent/'empty.jsonl')
    dry=guard.run(fixture,p,c,**opts)
    guard.run(fixture,p,c,execute=True,dry=dry,**opts)
    assert not (fixture/'empty').exists()


def test_forbidden_paths(fixture):
    for bad in ([],[''],['/'],['/absolute'],['..'],['.'],['group/../group/target'],
                ['group//target'],['group/target/'],['group/*'],['group/target']*2,
                ['.git/file'],['paper/file'],['group/db.wal'],['group/log.lock']):
        with pytest.raises(guard.Refused):
            guard.plan(fixture,bad)
    for bad in ('','/',fixture/'group/..'):
        if isinstance(bad,Path):bad=str(bad)
        with pytest.raises(guard.Refused):
            guard.plan(bad,['group/target'])


def test_hard_links_symlinks_parent_alias(fixture):
    target=fixture/'group'/'target'
    os.link(target,fixture/'retained_alias')
    (fixture/'sym').symlink_to(target)
    (fixture/'parent_alias').symlink_to(fixture/'group',target_is_directory=True)
    for name in ('group/target','retained_alias','sym','parent_alias/target'):
        with pytest.raises((OSError,guard.Refused)):
            guard.plan(fixture,[name])
    assert target.read_bytes()==b'unique synthetic test'


def test_fail_closed(fixture,monkeypatch):
    p,c,opts,dry=gate(fixture)
    bind=p['items'][0]
    path=fixture/'group/target'
    def reject(plan=p,checks=c,summary=dry,**kw):
        with pytest.raises((OSError,guard.Refused)):
            guard.run(fixture,plan,checks,execute=True,dry=summary,**{**opts,**kw})
        assert path.read_bytes()==b'unique synthetic test'
        assert not opts['journal'].exists()
    reject(active=True)
    reject(active=None)
    reject(protected={(bind['dev'],bind['ino'])})
    reject(summary=None)
    reject(summary={**dry,'count':2})
    reject(checks=[c[1],c[0],c[2]])
    reject(checks=c[:2])
    altered=copy.deepcopy(c)
    altered[0]['proof']['retained']='invalid'
    reject(checks=altered)
    reject(plan={**p,'items':p['items']*2})
    reject(checks=[guard.receipt(k,p,'same review',dict(copy=1)) for k in 'ABC'])
    with path.open() as fh:
        fcntl.flock(fh,fcntl.LOCK_SH)
        reject()
    monkeypatch.setattr(guard.time,'time_ns',lambda:c[2]['timestamp']+601*10**9)
    reject()


@pytest.mark.parametrize('change',['rename','content','parent','symlink','inode','alias','mount'])
def test_replaced_identity(fixture,change,monkeypatch):
    p,c,opts,dry=gate(fixture)
    path=fixture/'group/target'
    if change=='rename':
        path.rename(fixture/'renamed')
    elif change=='content':
        path.write_bytes(b'altered synthetic test')
    elif change=='parent':
        path.parent.rename(fixture/'initial')
        path.parent.mkdir()
        (fixture/'initial/target').rename(path)
    elif change=='symlink':
        path.parent.rename(fixture/'initial')
        path.parent.symlink_to(fixture/'initial',target_is_directory=True)
    elif change=='inode':
        path.rename(fixture/'prior')
        path.write_bytes(b'unique synthetic test')
    elif change=='alias':
        os.link(path,fixture/'alias')
    else:
        monkeypatch.setattr(guard,'mount',lambda fd:-1)
    with pytest.raises((guard.Refused,OSError)):
        guard.run(fixture,p,c,execute=True,dry=dry,**opts)
    assert not opts['journal'].exists()
    if change=='rename':
        assert (fixture/'renamed').is_file()
    else:
        assert path.is_file()


def test_misleading_dry_run_cannot_remove_other_target(fixture):
    p,c,opts,dry=gate(fixture)
    second=fixture/'group/other'
    second.write_bytes((fixture/'group/target').read_bytes())
    q=guard.plan(fixture,['group/other'])
    with pytest.raises(guard.Refused):
        guard.run(fixture,q,c,execute=True,dry=dry,**opts)
    assert second.exists()

def test_darwin_shared_root_is_narrow(monkeypatch):
    check=guard.check_shared_tmp
    root='/private/tmp'
    monkeypatch.setattr(guard.sys,'platform','darwin')
    for f in ['dpm214-a.json','dpm215-A_b.12.json']:
        assert check(root,f)
    for f in ['dpm213-1.json','x/dpm214-a.json','dpm214-a.json/foo','dpm215-a.json.bak',
              'DPM214-a.json','dpm215-.json','dpm214-output.txt','dpm214-*.json']:
        with pytest.raises(guard.Refused):
            check(root,f)
    monkeypatch.setattr(guard.sys,'platform','linux')
    with pytest.raises(guard.Refused):
        check(root,'dpm214-a.json')


def test_darwin_temporary_root_requires_sticky_and_root(monkeypatch):
    from types import SimpleNamespace
    import stat
    d=SimpleNamespace(st_uid=0,st_mode=stat.S_IFDIR|0o1777,st_dev=12,st_ino=23)
    monkeypatch.setattr(guard.os,'fstat',lambda fd:d)
    monkeypatch.setattr(guard,'mount',lambda fd:12)
    assert guard.directory(None,True)==[12,23,0,d.st_mode,12]
    d.st_uid=501
    with pytest.raises(guard.Refused):
        guard.directory(None,True)
    d.st_uid=0
    d.st_mode=stat.S_IFDIR|0o777
    with pytest.raises(guard.Refused):
        guard.directory(None,True)


def test_shared_root_synthetic_leaf_kinds(fixture,monkeypatch):
    # Keep every operation in the synthetic fixture. No writes to the shared root.
    base=str(fixture)
    original=guard.parent
    monkeypatch.setattr(guard,'parent',lambda root,rel:original(base,rel))
    f=fixture/'dpm214-synthetic.json'
    f.write_bytes(b'{}')
    assert guard._inspect('/private/tmp',f.name)['kind']=='file'
    d=fixture/'dpm215-synthetic.json'
    d.mkdir()
    with pytest.raises(guard.Refused):
        guard._inspect('/private/tmp',d.name)
    os.link(f,fixture/'alias')
    with pytest.raises(guard.Refused):
        guard._inspect('/private/tmp',f.name)

def test_linux_mount_stable_across_nodes_and_live_crossing_forbidden(monkeypatch):
    import io
    monkeypatch.setattr(guard.sys,'platform','linux')
    def state(n,mount='/scratch'):
        record=f"{n} 8 0:767 / {mount} rw - lustre disk rw\n"
        monkeypatch.setattr(guard,'open',lambda *a,**kw:io.StringIO(record),raising=False)
    def chain(m):
        return [[17,8,23,16832,m],[17,9,23,16832,m]]
    state(100)
    expected=guard.persistent_parents(chain(100))
    state(92)
    assert expected==guard.persistent_parents(chain(92))
    with pytest.raises(guard.Refused):
        guard.persistent_parents([chain(92)[0],chain(91)[1]])
    state(92,'/unrelated')
    assert expected!=guard.persistent_parents(chain(92))
