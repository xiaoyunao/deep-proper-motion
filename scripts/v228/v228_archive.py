#!/usr/bin/env python3
"""Read-only v2.27 query-payload manifest and exact restore check (Python 3.9+).

Use umask 077 and new private outputs outside both trees. Run on a suitable
allocated node for full hashing. All results go to stdout. The plan embeds the
exact signed entry and private object IDs. Keep it in a trusted private area.
A plan is NOT confirmation of archival. The verifier always reads all bytes.

    python3 -B v228_archive.py self-test
    python3 -B v228_archive.py plan "$B/v2.27" > "$PRIVATE/source.json"
    python3 -B v228_archive.py paths "$PRIVATE/source.json" > "$PRIVATE/files.nul"
    python3 -B v228_archive.py verify "$RESTORED" "$PRIVATE/source.json"

Use canonical absolute roots. Use the NUL-separated relative paths with an
approved transfer tool rooted at B/v2.27. An optional --hash-source on plan
scans every byte at origin. No command copies files or authorizes deletion.
Archive the reader, environment and replay dependencies separately. Check
actual parquet rows and cold queries with Catalogue after byte verification.
This tool checks POSIX modes, not ACLs, lease terms or backup independence.
"""
import argparse
from collections import Counter
from contextlib import contextmanager
import hashlib
import json
import os
from pathlib import Path
import re
import stat
import sys
import tempfile

PIN = "2ff18ee3bab1cd3da56ba26ff2d546a1869c5ac5bed87e5dc3c867b1ca1ecffa"
TOTAL = dict(n=262680024, b=73920227, c=23542832, single=149087316,
             visits=4467749371, moved=324, origins=17339,
             statuses=dict(processed=256252708, partial=1347389, no_local=5079927))
COUNTS = (238, 2266, 418535027707, 256)
LIMIT = 64 * 2**20
OPEN = os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK


def check(condition, msg):
    if not condition:
        raise ValueError(msg)


def unique(items):
    result = dict(items)
    check(len(result) == len(items), "duplicate JSON key")
    return result


def digest(data):
    return hashlib.sha256(data).hexdigest()


def identity(s):
    return (s.st_dev, s.st_ino)


def stamp(s):
    return identity(s) + (s.st_size, s.st_mtime_ns, s.st_ctime_ns)


@contextmanager
def directory(path, child=False, parent=None):
    fd = os.open(path, OPEN | os.O_DIRECTORY, dir_fd=parent)
    try:
        s = os.fstat(fd)
        if child:
            check(s.st_uid == os.geteuid() and not (s.st_mode & 0o022),
                  "unsafe ownership or writable directory: " + str(path))
        yield fd
    finally:
        os.close(fd)


@contextmanager
def private_root(path):
    path = Path(path)
    check(path.is_absolute() and '..' not in path.parts, "use canonical absolute root")
    # Traverse each component with O_NOFOLLOW. The product may be 0755 below
    # a private project directory. Require a real owner-only boundary.
    from contextlib import ExitStack
    with ExitStack() as stack:
        fd = stack.enter_context(directory('/'))
        inside = False
        for ix,name in enumerate(path.parts[1:], 1):
            # Owner-only scratch encloses the group-writable project parent.
            # The signed product is itself 0700. Check both independent
            # barriers; never relax access to a file or directory.
            parent = inside and name == "deep-proper-motion" and Path(*path.parts[:ix]) == Path(os.environ.get("PSCRATCH","/nonexistent")) and path.parts[ix+1:ix+2] in (("v2.27",),("v2.28",))
            fd = stack.enter_context(directory(name, child=inside and not parent, parent=fd))
            if parent:
                info = os.fstat(fd)
                check(info.st_uid == os.geteuid() and info.st_gid == os.getegid() and
                      info.st_mode & 7 == 0 and os.stat(path.parts[ix+1],dir_fd=fd,follow_symlinks=False).st_mode & 0o077 == 0,
                      "source owner boundaries")
            s = os.fstat(fd)
            inside |= s.st_uid == os.geteuid() and not (s.st_mode & 0o077)
        check(inside, "need owner-only root or private ancestor and secure subdirectories")
        yield fd


def inspect_file(root, rel, mode, expected_size=None):
    from contextlib import ExitStack
    names = rel.split('/')
    check(all(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9._-]*', n) for n in names),
          "unsafe relative path")
    with ExitStack() as stack:
        fd = root
        for part in names[:-1]:
            fd = stack.enter_context(directory(part, True, fd))
        before = os.stat(names[-1], dir_fd=fd, follow_symlinks=False)
        check(stat.S_ISREG(before.st_mode) and before.st_nlink == 1 and
              before.st_uid == os.geteuid() and not (before.st_mode & 0o022),
              "unsafe file type, owner, permissions or link: " + rel)
        if expected_size is not None:
            check(before.st_size == expected_size, "size mismatch: " + rel)
        payload = None
        with os.fdopen(os.open(names[-1], OPEN, dir_fd=fd), 'rb') as handle:
            check(stamp(os.fstat(handle.fileno())) == stamp(before), "file changed: " + rel)
            if mode == "bytes":
                check(before.st_size <= LIMIT, "metadata oversized")
                payload = handle.read(LIMIT + 1)
                check(len(payload) == before.st_size, "metadata truncated")
            elif mode == "hash":
                h = hashlib.sha256()
                for chunk in iter(lambda: handle.read(4 * 2**20), b''):
                    h.update(chunk)
                payload = h.hexdigest()
            else:
                check(mode == "stat", "unknown read mode")
            check(stamp(os.fstat(handle.fileno())) == stamp(before), "file changed: " + rel)
        after = os.stat(names[-1], dir_fd=fd, follow_symlinks=False)
        check(stamp(after) == stamp(before), "path changed: " + rel)
        return identity(before), payload


def records(raw, pin=PIN):
    check(digest(raw) == pin, "release SHA256 differs from pinned entry")
    doc = json.loads(raw, object_pairs_hook=unique)
    p, ix = doc['parts'], doc['lookup']
    check(doc['version'] == 'v2.27' and doc['unprocessed'] == dict(A=0, B=0, C=0),
          "not the completed product")
    check(ix['version'] == 1 and ix['n'] == doc['n'] == doc['completed']['n']
          and ix['order'] == sorted(p) and set(ix['sky']) == set(p), "index shape")
    rows = [('release.json', pin, len(raw)), ('release.sha256', digest((pin+'\n').encode()), 65)]
    fields = ('n','b','c','visits','single','moved')
    totals, statuses, batches = Counter(), Counter(), set()
    for name, rec in sorted(p.items()):
        check(re.fullmatch(r'W?[0-9]{4}-[0-9]+', name), "bad partition identifier")
        batch, part = name.split('-')
        batches.add(batch)
        check(rec['path'] == f'products/{batch}/{part}/catalogue.parquet',
              "unexpected catalogue path")
        check(0 <= rec['c'] <= rec['b'] <= rec['n'] and rec['n'] == sum(rec['states'].values()),
              "partition layer counts")
        totals.update({k:rec[k] for k in fields + ('bytes',)})
        statuses.update(rec['states'])
        rows.append((rec['path'], rec['sha256'], rec['bytes']))
    check(batches == set(doc['batches']), "incomplete batch map")
    check(all(totals[k] == doc['completed'][k] for k in fields)
          and dict(statuses) == doc['completed']['statuses'], "inconsistent release counts")
    n = 0
    for bucket, (path, tag, size) in sorted(ix['physical'].items()):
        check(re.fullmatch(r'[0-9a-f]{2}',bucket) and path == f'lookup/{bucket}-{tag}.u64',
              "unexpected lookup path")
        rows.append((path, tag, size * 8))
        n += size
    check(n == doc['n'], "incomplete lookup")
    check(len({r[0] for r in rows}) == len(rows) and all(
        re.fullmatch(r'[0-9a-f]{64}', tag) and type(size) is int and size > 0
        for _,tag,size in rows), "duplicate path, bad size or SHA")
    if pin == PIN:
        check(doc['completed'] == TOTAL and
              (len(batches), len(p), totals['bytes'], len(ix['physical'])) == COUNTS,
              "unexpected full release totals")
    return rows


def scan(root, full, prior=None, pin=PIN):
    with private_root(root) as fd:
        root_id = identity(os.fstat(fd))
        head, raw = inspect_file(fd,'release.json','bytes')
        rows = records(raw,pin)
        tag_id, tag = inspect_file(fd,'release.sha256','bytes',65)
        check(tag == (pin+'\n').encode(), "signature file mismatch")
        ids = [root_id, head, tag_id]
        for rel, expected, size in rows[2:]:
            key, actual = inspect_file(fd,rel,'hash' if full else 'stat',size)
            if full:
                check(actual == expected, "checksum mismatch: " + rel)
            ids.append(key)
        check(len(set(ids)) == len(ids), "duplicate file identity")
        if prior is not None:
            check(full and set(ids).isdisjoint(prior), "source and destination share objects")
            return dict(result="all_query_payload_bytes_verified", signature=pin,
                        files=len(rows), bytes=sum(t[2] for t in rows),
                        requires="independent cold queries, replay archive and ACL checks")
        return dict(format='v228-private-plan-1', release=raw.decode('utf8'),
                    full_source_hash=full, objects=ids, bytes=sum(t[2] for t in rows),
                    scope='query files only, excluding environment and replay inputs')


def read_plan(path, pin=PIN):
    path = Path(path)
    check(path.is_absolute() and path.stat().st_uid == os.geteuid()
          and not (path.stat().st_mode & 0o077), "use private absolute plan path (mode 0600)")
    with private_root(path.parent) as fd:
        _, data = inspect_file(fd,path.name,'bytes')
    plan = json.loads(data, object_pairs_hook=unique)
    check(plan['format'] == 'v228-private-plan-1', "unknown plan format")
    rows = records(plan['release'].encode(),pin)
    ids = set(map(tuple,plan['objects']))
    check(len(ids) == len(plan['objects']) == len(rows)+1 and
          plan['bytes'] == sum(x[2] for x in rows), "incomplete inventory")
    return rows, ids


def selftest():
    def reject(fn):
        try:
            fn()
        except (ValueError, OSError):
            return
        raise RuntimeError("bad input accepted")
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp).resolve()
        src, dst = base/'source', base/'restored'
        name = 'products/0000/0/catalogue.parquet'
        lookup = f"lookup/00-{digest(bytes(8))}.u64"
        rec = dict(n=1,b=1,c=0,visits=3,single=1,moved=0)
        states = dict(processed=1)
        meta = dict(version='v2.27',unprocessed=dict(A=0,B=0,C=0),batches={'0000':'sample'},
                    n=1,completed=dict(rec,statuses=states),
                    parts={'0000-0':dict(rec,path=name,bytes=3,sha256=digest(b'abc'),states=states)},
                    lookup=dict(version=1,n=1,order=['0000-0'],sky={'0000-0':[0]},
                                physical={'00':[lookup,digest(bytes(8)),1]}))
        raw = json.dumps(meta).encode()
        pin = digest(raw)
        for root in (src,dst):
            root.mkdir(mode=0o700)
            for rel, data in (('release.json',raw),('release.sha256',(pin+'\n').encode()),
                              (name,b'abc'),(lookup,bytes(8))):
                p = root/rel
                p.parent.mkdir(parents=True,exist_ok=True)
                p.write_bytes(data)
        plan = base/'test.json'
        plan.write_text(json.dumps(scan(src,True,pin=pin)))
        rows, ids = read_plan(plan,pin)
        check(len(rows) == 4 and scan(dst,True,ids,pin)['files'] == 4, "round trip")
        reject(lambda: scan(src,True,ids,pin))
        reject(lambda: scan(src,True))
        (dst/name).write_bytes(b'bad')
        reject(lambda: scan(dst,True,ids,pin))
        (dst/name).write_bytes(b'abc')
        (dst/name).chmod(0o666)
        reject(lambda: scan(dst,True,ids,pin))
        (dst/name).chmod(0o600)
        (dst/lookup).rename(dst/'backup')
        reject(lambda: scan(dst,True,ids,pin))
        (dst/lookup).symlink_to(dst/'backup')
        reject(lambda: scan(dst,True,ids,pin))
        for change in ("../out", "/tmp/invalid"):
            meta['parts']['0000-0']['path'] = change
            bad = json.dumps(meta).encode()
            reject(lambda: records(bad,digest(bad)))
        meta['parts']['0000-0']['path'] = name
        meta['completed']['visits'] += 1
        bad = json.dumps(meta).encode()
        reject(lambda: records(bad,digest(bad)))
    print('PASS synthetic round trip, same tree, pin, corrupt bytes, mode, missing file, link, paths and totals')


def main():
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='cmd',required=True)
    sub.add_parser('self-test')
    p = sub.add_parser('plan')
    p.add_argument('root')
    p.add_argument('--hash-source',action='store_true')
    sub.add_parser('paths').add_argument('plan')
    p = sub.add_parser('verify')
    p.add_argument('restored')
    p.add_argument('plan')
    args = parser.parse_args()
    if args.cmd == 'self-test':
        selftest()
    elif args.cmd == 'plan':
        print(json.dumps(scan(args.root,args.hash_source),separators=(',',':')))
    elif args.cmd == 'paths':
        rows, _ = read_plan(args.plan)
        sys.stdout.buffer.write(b''.join(rel.encode()+b'\0' for rel,_,_ in rows))
    else:
        _, ids = read_plan(args.plan)
        print(json.dumps(scan(args.restored,True,ids),indent=2))


if __name__ == '__main__':
    main()
