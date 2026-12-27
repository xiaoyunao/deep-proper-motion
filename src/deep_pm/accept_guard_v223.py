"""Final exact-path gate for separately audited v2.23 cleanup. No executable entry point.

The caller must inspect the actual history, cold replay, scheduler, users, open
handles and current protection graph, keeping those records privately. Receipts
bind that external evidence to one local manifest. This is not an alternative
to the independent A, B and C checks. No discovery, recursion or retry.
"""
from contextlib import contextmanager
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import stat
import sys
import time

DIR = os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW
FILE = os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK
GUARD = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
FORBIDDEN = frozenset({'.git','.svn','.hg','.ssh','.aws','.gnupg','.trash',
                      'paper','manuscript','mobile documents','cloudstorage'})
RECOVERY = ('-wal','-journal','-shm','.wal','.journal','.lock','.pem','.key','.tex','.bib',
            '.sh','.py','.ipynb','.md','.rst','.pro','.c','.rs','.js','.cpp')


class Refused(ValueError):
    """The manifest or one of its external preconditions is stale or unsafe."""


def require(value, message):
    if not value:
        raise Refused(message)


def encoded(value):
    return json.dumps(value, ensure_ascii=True, sort_keys=True, separators=(',',':'),
                      allow_nan=False).encode('ascii')


def seal(value):
    return hashlib.sha256(encoded(value)).hexdigest()


def segments(name):
    require(isinstance(name,str) and name and not name.startswith('/'), 'relative path required')
    parts=name.split('/')
    require(all(q not in ('','.','..') and q.casefold() not in FORBIDDEN for q in parts),
            'unsafe component')
    require(not any(c in '*?[]\\' or ord(c)<32 or ord(c)==127 for c in name),
            'ambiguous path')
    return parts


def root_name(root):
    name=os.fspath(root)
    require(isinstance(name,str) and name.startswith('/') and os.path.realpath(name)==name,
            'canonical absolute root required')
    require(len(segments(name[1:]))>=2 and Path(name)!=Path.home(), 'root too broad')
    return name


def mount(fd):
    # Device identity alone misses bind mounts on Linux.
    if sys.platform.startswith('linux'):
        with open(f'/proc/self/fdinfo/{fd}',encoding='ascii') as f:
            for row in f:
                if row.startswith('mnt_id:'):
                    return int(row.split()[1])
        raise Refused('mount identity unavailable')
    return os.fstat(fd).st_dev


def persistent_parents(ancestors):
    """Bind the persistent mount, not a namespace-local Linux mount number.

    Each live traversal still has to stay on one numeric mnt_id. Across Slurm
    allocations also require a matching device, root, mount point, filesystem
    type and source, in addition to each pinned directory's inode and owner.
    """
    if not sys.platform.startswith('linux'):
        return ancestors
    ident=ancestors[0][-1]
    with open('/proc/self/mountinfo',encoding='ascii',errors='surrogateescape') as f:
        for row in f:
            head,tail=row.split(' - ',1)
            fields=head.split()
            if int(fields[0])==ident:
                fs=fields[2:5]+tail.split()[:2]
                require(len(fs)==5 and all(a[-1]==ident for a in ancestors),'inconsistent mount')
                return [a[:-1]+[fs] for a in ancestors]
    raise Refused('persistent Linux mount identity unavailable')


def check_shared_tmp(root, rel):
    # The sole exception for a shared, non-user-owned directory is the
    # direct parent of two families of duplicated Mac summary files.
    if root!='/private/tmp':
        return False
    require(sys.platform=='darwin' and re.fullmatch(r'dpm21[45]-[A-Za-z0-9_.-]+\.json',rel),
            'unapproved shared temporary path')
    return True


def directory(fd, shared_tmp=False):
    d=os.fstat(fd)
    require(stat.S_ISDIR(d.st_mode),'not a directory')
    if shared_tmp:
        require(d.st_uid==0 and stat.S_IMODE(d.st_mode)==0o1777,'unsafe Darwin temporary root')
    else:
        require(d.st_uid==os.getuid(), 'unexpected directory owner')
    return [d.st_dev,d.st_ino,d.st_uid,d.st_mode,mount(fd)]


@contextmanager
def parent(root, rel):
    """Resolve every component with openat, keeping the final directory pinned."""
    dirs=segments(rel)
    leaf=dirs.pop()
    shared_tmp=check_shared_tmp(root,rel)
    require(not leaf.casefold().endswith(RECOVERY), 'protected suffix')
    fd=os.open('/',DIR)
    try:
        for name in root[1:].split('/'):
            nxt=os.open(name,DIR,dir_fd=fd)
            os.close(fd)
            fd=nxt
        ancestors=[directory(fd,shared_tmp)]
        for part in dirs:
            nxt=os.open(part,DIR,dir_fd=fd)
            os.close(fd)
            fd=nxt
            d=directory(fd)
            require((d[0],d[-1])==(ancestors[0][0],ancestors[0][-1]), 'mount crossing')
            ancestors.append(d)
        yield fd, leaf, ancestors
    finally:
        os.close(fd)


def identity(st):
    return dict(dev=st.st_dev,ino=st.st_ino,links=st.st_nlink,size=st.st_size,
                blocks=st.st_blocks,mtime=st.st_mtime_ns,ctime=st.st_ctime_ns,
                uid=st.st_uid,mode=st.st_mode,flags=getattr(st,'st_flags',0))


def _inspect(root, rel, expected=None, *, execute=False):
    with parent(root,rel) as (pfd,leaf,ancestors):
        def entry():
            return identity(os.stat(leaf,dir_fd=pfd,follow_symlinks=False))
        meta=entry()
        stable=persistent_parents(ancestors)
        is_dir=stat.S_ISDIR(meta['mode'])
        require(meta['uid']==os.getuid() and meta['dev']==ancestors[0][0], 'root-device or owner mismatch')
        if root=='/private/tmp':
            require(stat.S_ISREG(meta['mode']) and meta['links']==1,'temporary JSON must be a single-link regular file')
        require((stat.S_ISREG(meta['mode']) and meta['links']==1) or is_dir, 'not single-link file or directory')
        if expected is not None:
            require(all(meta[k]==expected[k] for k in meta) and stable==expected['parents'],
                    'object or parent changed')
        fd=os.open(leaf, DIR if is_dir else FILE, dir_fd=pfd)
        try:
            require(identity(os.fstat(fd))==meta and mount(fd)==ancestors[0][-1], 'changed after open')
            # Cooperating writers are excluded. Caller must independently rule out
            # non-cooperating processes, remote jobs and aliases before arming C.
            if not is_dir:
                fcntl.flock(fd, fcntl.LOCK_EX|fcntl.LOCK_NB)
            h=hashlib.sha256()
            if is_dir:
                require(not os.listdir(fd), 'directory not empty')
                h.update(b'empty directory')
            else:
                for chunk in iter(lambda:os.read(fd,4*1024**2),b''):
                    h.update(chunk)
            obj=dict(**meta,rel=rel,sha=h.hexdigest(),parents=stable,kind='dir' if is_dir else 'file')
            if expected is not None:
                require(expected==obj, 'changed manifest identity')
            with parent(root,rel) as (_,_,now):
                require(now==ancestors and persistent_parents(now)==stable and
                        identity(os.fstat(fd))==meta and entry()==meta,
                        'pathname or inode changed')
                if execute:
                    require(expected is not None, 'no manifest')
                    op=os.rmdir if is_dir else os.unlink
                    op(leaf,dir_fd=pfd)
                    # APFS keeps a positive directory link count on a pinned
                    # descriptor after rmdir. The directory entry must be gone.
                    try:
                        entry()
                    except FileNotFoundError:
                        pass
                    else:
                        raise Refused('name still present after operation')
                    if not is_dir:
                        require(os.fstat(fd).st_nlink==0,'link remains after operation')
            return obj
        finally:
            os.close(fd)


def plan(root, relatives):
    base=root_name(root)
    require(not isinstance(relatives,(str,bytes)), 'supply exact path list')
    names=list(relatives)
    require(names and len(set(names))==len(names),'empty or repeated manifest')
    items=[_inspect(base,n) for n in names]
    require(len({(q['dev'],q['ino']) for q in items})==len(items),'aliased targets')
    return dict(root=base,items=items,guard=GUARD)


def receipt(stage, p, reason, proof):
    """Record one independently passed check; caller persists full underlying evidence."""
    require(stage in ('A','B','C') and isinstance(proof,dict) and proof,'missing independent evidence')
    require(isinstance(reason,str) and reason.strip(),'review reason required')
    data=dict(stage=stage,status='PASS',batch=seal(p),guard=GUARD,uid=os.getuid(),
              timestamp=time.time_ns(),reason=reason,proof=proof,evidence=seal(proof))
    return {**data,'seal':seal(data)}


def validate(root,p,checks,active,protected):
    base=root_name(root)
    require(p['root']==base and p['guard']==GUARD,'root or guard changed')
    require(active is False,'active or unknown job state')
    require(isinstance(protected,(set,frozenset)) and all(
        isinstance(k,tuple) and len(k)==2 and all(isinstance(i,int) for i in k) for k in protected),
        'expected protected set of (device,inode)')
    batch=seal(p)
    require([q['stage'] for q in checks]==['A','B','C'],'incomplete receipt set')
    last=0
    for q in checks:
        require(q['seal']==seal({k:v for k,v in q.items() if k!='seal'}) and
                q['evidence']==seal(q['proof']) and q['proof'] and q['reason'].strip() and
                q['guard']==GUARD and q['uid']==os.getuid() and q['batch']==batch and
                q['status']=='PASS' and last<=q['timestamp'],'receipt mismatch')
        last=q['timestamp']
    require(len({q['evidence'] for q in checks})==3,'reused evidence')
    require(0<=time.time_ns()-last<=600*10**9,'expired C')
    targets={(q['dev'],q['ino']) for q in p['items']}
    require(0<len(targets)==len(p['items'])==len({q['rel'] for q in p['items']}),'repeated target')
    require(targets.isdisjoint(protected),'retained dependency')
    return dict(batch=batch,seals=[q['seal'] for q in checks],count=len(p['items']),
                logical=sum(q['size'] for q in p['items']),allocated=sum(q['blocks']*512 for q in p['items']))


def run(root,p,checks,*,active,protected,journal,execute=False,dry=None):
    """Dry run by default. Execute requires the same checks, dry response and a new journal.

    Journal is an absolute, absent pathname in an existing private audit directory.
    Always inspect any earlier journal before resuming. Never retry a partial batch.
    """
    require(execute is False or execute is True,'explicit boolean required')
    base=root_name(root)
    info=validate(base,p,checks,active,protected)
    log=os.fspath(journal)
    require(log.startswith('/') and os.path.realpath(log)==log and not os.path.lexists(log),
            'noncanonical or consumed journal')
    where,leaf=os.path.split(log)
    segments(leaf)
    require(root_name(where)==where and os.stat(where).st_uid==os.getuid(),'journal outside private directory')
    require(all(log!=os.path.join(base,x['rel']) and where!=os.path.join(base,x['rel'])
                for x in p['items']),'journal conflict')
    for q in p['items']:
        _inspect(base,q['rel'],q)
    summary=dict(**info,journal=log,dry_run=True)
    if not execute:
        return summary
    require(dry==summary,'dry-run receipt changed')
    require(validate(base,p,checks,active,protected)==info,'batch changed')
    with parent(where,leaf) as (dfd,name,_):
        out=os.open(name,os.O_CREAT|os.O_EXCL|os.O_WRONLY|os.O_NOFOLLOW,0o600,dir_fd=dfd)
    with os.fdopen(out,'wb') as f:
        def event(state,**kwargs):
            f.write(encoded(dict(time=time.time_ns(),state=state,**kwargs))+b'\n')
            f.flush()
            os.fsync(f.fileno())
        event('begin',**info)
        for i,q in enumerate(p['items']):
            event('intent',index=i,object_sha=seal(q))
            try:
                require(0<=time.time_ns()-checks[2]['timestamp']<=600*10**9,'expired during batch')
                _inspect(base,q['rel'],q,execute=True)
            except Exception as exc:
                event('halt',index=i,error=repr(exc))
                raise
            event('removed',index=i,logical=q['size'],allocated=q['blocks']*512)
        event('complete',**info)
    return {**summary,'dry_run':False}
