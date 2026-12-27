"""Mac-only provenance and cold replay for isolated copies of public aggregates.

Local A and local B are read-only with respect to every original. The global B
additionally requires the independent retained-server cold read, never inferred
here. This script does not take directory or filename arguments.
"""
from collections import Counter
from hashlib import sha256
import csv
import ctypes
import struct
import json
import os
from pathlib import Path
import re
import stat
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from deep_pm import accept_guard_v223 as guard

require = guard.require
BASE = '8bb48aa4a71e820b479e4abae1e9089134889d2c'
AUDIT = Path.home() / '.local/share/deep-proper-motion/v223'
LOG = AUDIT / ('mac-public-'+guard.GUARD[:10])
REVIEWS = tuple(ROOT.parent / f'dpm-v{v}-review' for v in (216,219))
PRIOR = REVIEWS[1] / 'mac_inventory.csv'
PRIOR_SHA = '7842a74c31a6f7e5210dfeca5967174a3eb5b254cdb3c75472e90dd3571b6687'
TABLES=tuple(range(214,220))
TMP = Path('/private/tmp')
SIGN = sha256(Path(__file__).read_bytes()).hexdigest()
PRODUCERS = {
    '214': {'host':'bench','bench':'bench','replay':'replay','old':'graph','GAH':'graph',
            'U':'graph','agreement':'graph','switch':'switch','terms':'terms',
            'support':'support','science':'final','lock':'final','ledger':'ledger'},
    '215': {'centered':'control','lock':'factorial','intake':'intake',
            'network':'network','factorial':'factorial','ledger':'ledger'},
}


def exact_names():
    return sorted(f'dpm{v}-{k}.json' for v,r in PRODUCERS.items() for k in r)


def read(path):
    return json.loads(path.read_bytes())


def stamp(path, obj):
    with path.open('xb') as f:
        f.write(guard.encoded(obj)+b'\n')
        f.flush()
        os.fsync(f.fileno())


def git(*args):
    return subprocess.check_output(['git','-C',str(ROOT),*args])


def evidence(path):
    return sha256(path.read_bytes()).hexdigest()


def signed(rel, ref=BASE):
    return git('show',ref+':'+rel)


def private_size(path):
    # Darwin sys/attr.h ATTR_CMN_RETURNED_ATTRS, ATTR_CMNEXT_PRIVATESIZE,
    # FSOPT_NOFOLLOW | FSOPT_ATTR_CMN_EXTENDED. No HFS or non-Apple reuse.
    request=ctypes.create_string_buffer(struct.pack('HHIIIII',5,0,0x80000000,0,0,0,8))
    result=ctypes.create_string_buffer(128)
    rc=ctypes.CDLL(None,use_errno=True).getattrlist(os.fsencode(path),request,result,128,0x21)
    if rc or struct.unpack_from('I',result.raw,20)[0]!=8:return None
    return struct.unpack_from('Q',result.raw,24)[0]


def state():
    f = os.statvfs(TMP)
    raw = subprocess.check_output(['/usr/sbin/diskutil','info','/System/Volumes/Data']).decode()
    require('APFS' in raw and (Path('/System/Volumes/Data')/'private/tmp').samefile(TMP), 'unknown volume')
    snap = subprocess.check_output(['/usr/bin/tmutil','listlocalsnapshots','/System/Volumes/Data']).decode()
    return dict(time=time.time_ns(),free_bytes=f.f_bavail*f.f_frsize,free_files=f.f_favail,
                volume='APFS data',snapshots=max(len(snap.splitlines())-1,0),
                df=subprocess.check_output(['/bin/df','-ki',str(TMP)]).decode(),
                paths={str(p):guard.identity(p.lstat()) for p in (TMP,TMP.parent,Path('/tmp'))})


def setup():
    require(sys.platform=='darwin' and os.getuid()!=0 and __debug__, 'Darwin user mode only')
    os.umask(0o077)
    require(AUDIT.resolve()==AUDIT and AUDIT.lstat().st_uid==os.getuid()
            and stat.S_IMODE(AUDIT.lstat().st_mode)==0o700,'untrusted audit root')
    require(Path('/tmp').resolve()==TMP, 'changed tmp alias')
    require(git('remote','get-url','origin').decode().strip().removesuffix('.git')
            .endswith('/xiaoyunao/deep-proper-motion'), 'wrong repository')
    subprocess.run(['git','-C',str(ROOT),'merge-base','--is-ancestor',BASE,'HEAD'],check=True)
    LOG.mkdir(exist_ok=True,mode=0o700)
    require(LOG.resolve()==LOG and LOG.lstat().st_uid==os.getuid()
            and stat.S_IMODE(LOG.lstat().st_mode)==0o700,'untrusted evidence folder')


def binding_check(item):
    name=item['rel']
    v,key=re.fullmatch(r'dpm(21[45])-([a-zA-Z]+)\.json',name).groups()
    module=PRODUCERS[v][key]
    producer='scripts/v214-ledger.py' if module=='ledger' else f'src/deep_pm/stellar_{module}_v{v}.py'
    summary=f'results/summary/v{v}_{key}.json'
    local=ROOT/summary
    candidate=TMP/name
    body=signed(summary)
    require(sha256(body).hexdigest()==item['sha'] and body==signed(summary,'HEAD')==local.read_bytes(),
            'not an exact tracked and unchanged copy')
    require(local.resolve()==local and local.is_file() and local.lstat().st_uid==os.getuid()
            and not local.samefile(candidate),'substituted or alias')
    require(not git('status','--porcelain','--',summary),'uncommitted replacement')
    record=json.loads(body)
    require(isinstance(record,dict) and bool(record),'missing aggregate')
    module_bytes=signed(producer)
    require(b'.json' in module_bytes,'missing producer')
    ledger=f'results/summary/v{v}_ledger.json'
    allocations=json.loads(signed(ledger))
    seen=Counter(q['state'] for q in allocations['allocations'])
    require(allocations['open']==0 and seen['COMPLETED'] and
            set(seen)<=set('COMPLETED CANCELLED FAILED TIMEOUT OUT_OF_MEMORY NODE_FAIL'.split()), 'unterminated run')
    t=candidate.lstat()
    require(not t.st_flags and abs(t.st_mtime-local.lstat().st_mtime)<1
            and 0 < local.lstat().st_birthtime-t.st_birthtime < 60,'not paired Mac export')
    attrs=subprocess.check_output(['/usr/bin/xattr','-s',str(candidate)]).decode().splitlines()
    require(set(attrs)<={'com.apple.provenance'},'unexpected metadata')
    report=read(ROOT/'results/summary/v223_history.json')['experiments'][v]
    history=read(ROOT/'results/summary/v223_history_sources.json')['aggregates'][summary]
    require(summary in report['aggregate_files'] and history['sha256_decoded']==item['sha'],'archive mismatch')
    return dict(key=name,xattrs=attrs,private_bytes=private_size(candidate),object_hash=guard.seal(item),device=t.st_dev,inode=t.st_ino,
                file=str(candidate),category='temporary duplicate of committed aggregate',
                alternate=summary,blobs=history['history'],purpose=key,experiment=v,phases=dict(seen),
                receipt=ledger,receipt_digest=sha256(signed(ledger)).hexdigest(),
                report=report['report'],report_commit=report['source_commit'],producer=producer,
                producer_hash=sha256(module_bytes).hexdigest(),
                copy_lead_seconds=local.lstat().st_birthtime-t.st_birthtime,
                reconstruction='git cat-file blob '+history['blob'],cost_node_hours=0,
                alternate_hash=evidence(local),aliases=['/tmp/'+name,'/System/Volumes/Data/private/tmp/'+name])


def reviewed_directories():
    # Prior private records constrain the scan. They are not deletion evidence.
    require(PRIOR.resolve()==PRIOR and evidence(PRIOR)==PRIOR_SHA,'review changed')
    result={}
    with PRIOR.open() as f:
        for r in csv.DictReader(f):
            p=Path(r['path']).resolve()
            if p.parent not in REVIEWS or r['class']!='A':continue
            require(re.fullmatch(r'export\.[A-Za-z0-9]{6}',p.name) and p.lstat().st_uid==os.getuid()
                    and p.resolve()==p and r['matching_aggregates']==r['files'],'non-staging path')
            result[p]=r
    require(len(result)==35,'review history missing')
    return result


def project_receipts():
    # Include nonworktree inventories, current logs and orphaned science receipts.
    inventory=[]
    recovered={}
    for base in [*REVIEWS,Path.home()/'.dpm214',ROOT/'logs',ROOT/'configs']:
        require(base.resolve()==base and base.is_dir(),'private location changed')
        for d,dirs,files in os.walk(base,followlinks=False):
            for name in sorted(dirs+files):
                p=Path(d)/name
                st=p.lstat()
                if st.st_uid!=os.getuid():continue
                row=dict(path=str(p),stat=guard.identity(st),class_='retained: untracked, code, private or historical')
                if stat.S_ISREG(st.st_mode):
                    row['sha']=evidence(p)
                    if base==ROOT/'logs' and name.startswith('v02_') and name.endswith('_summary.json'):
                        t=read(p)
                        recovered[name]=dict(sha=row['sha'],retention='only original, do not remove',
                                         effect={k:v for k,v in t.items() if k!='receipt'},
                                         use='invalidated' if 'invalid' in name else 'historical repeat')
                elif stat.S_ISLNK(st.st_mode):
                    row['destination']=os.readlink(p)
                inventory.append(row)
    return dict(local_records=inventory,early=recovered)


def export_check(base,item,reference):
    target=base/item['rel']
    canonical=target.resolve()
    require(canonical==target and base in REVIEWS and target.parent.parent==base,'nonlocal export')
    row=reviewed_directories()[target.parent]
    require(re.fullmatch(r'[0-9A-Za-z_]+[.]json',target.name),'unapproved extension')
    match=[s for s,x in reference.items() if re.fullmatch('results/summary/v21[6789]_'+re.escape(target.name),s)
           and x['sha256_decoded']==item['sha']]
    require(len(match)==1,'no unique historical substitute')
    alternate=match[0]
    local=ROOT/alternate
    require(local.resolve()==local and local.is_file() and not target.samefile(local)
            and not git('status','--porcelain','--',alternate),'pending changes or alias')
    raw=signed(alternate)
    require(raw==signed(alternate,'HEAD')==local.read_bytes()==target.read_bytes() and bool(json.loads(raw)),
            'export not identical')
    st=target.lstat()
    require(-1800 < st.st_mtime-local.lstat().st_mtime < 1 and not st.st_flags,'unexpected dates')
    attrs=subprocess.check_output(['/usr/bin/xattr','-s',str(target)]).decode().splitlines()
    require(set(attrs)<={'com.apple.provenance'},'unrecognized xattrs')
    version=local.name[1:4]
    ledger='results/summary/v'+version+'_ledger.json'
    allocations=json.loads(signed(ledger))
    seen=Counter(q['state'] for q in allocations['allocations'])
    require(allocations['open']==0 and seen['COMPLETED'] and
            set(seen)<=set('COMPLETED CANCELLED FAILED TIMEOUT OUT_OF_MEMORY NODE_FAIL'.split()),'unfinished phase')
    current=read(ROOT/'results/summary/v223_history.json')['experiments'][version]
    require(alternate in current['aggregate_files'] and source_tables(version),'receipt not archived')
    return dict(key=item['rel'],local_path=str(target),object_hash=guard.seal(item),inventory_id=row['ID'],
        original_inventory=PRIOR_SHA,experiment=version,private_bytes=private_size(target),kind='completed aggregate transfer copy',
        alternate=alternate,sha=evidence(local),blobs=reference[alternate]['history'],code=current['code'],
        verification=source_tables(version),report=current['report'],commit=current['source_commit'],
        jobs=dict(seen),ledger=ledger,receipt_digest=sha256(signed(ledger)).hexdigest(),
        reconstruction='git cat-file blob '+reference[alternate]['blob'],cost_node_hours=0,attrs=attrs)


def source_tables(v):
    return sha256(signed(f'scripts/v{v}-tables.py')).hexdigest()


def archive():
    before=state()
    bounded=sorted(p for p in TMP.iterdir() if p.name.startswith(('dpm214-','dpm215-'))
                   and p.lstat().st_uid==os.getuid())
    require(set(exact_names())<={p.name for p in bounded},'incomplete export')
    retained=[]
    for p in bounded:
        if p.name in exact_names():
            continue
        t=p.lstat()
        why={'dpm214-libs':'environment and code','dpm215-control.json':'invalidated sole historical readout',
             'dpm215-science.json':'pre-export fields differ from tracked report'}.get(p.name,'not authorized JSON')
        retained.append(dict(path=str(p),status='protect',reason=why,meta=guard.identity(t),
                              digest=evidence(p) if stat.S_ISREG(t.st_mode) else None))
    plans=[]
    pilot=['dpm214-agreement.json']
    for group in (pilot, [k for k in exact_names() if k not in pilot]):
        plan=guard.plan(TMP,group)
        bound=[binding_check(item) for item in plan['items']]
        proof=dict(head=git('rev-parse','HEAD').decode().strip(),frozen=BASE,script=SIGN,objects=bound)
        first=guard.receipt('A',plan,'Archived local staging copy equals signed Git and working aggregate. Historical jobs terminal.',proof)
        plans.append(dict(manifest=plan,receipt=first,batch=guard.seal(plan),logical=sum(q['size'] for q in plan['items']),
                          allocated=sum(q['blocks']*512 for q in plan['items'])))
    extra=project_receipts()
    reference=read(ROOT/'results/summary/v223_history_sources.json')['aggregates']
    paths=reviewed_directories()
    for base,expected in zip(REVIEWS,(86,28)):
        relatives=[]
        for d,row in paths.items():
            if d.parent!=base:continue
            staged=sorted(p.relative_to(base).as_posix() for p in d.iterdir())
            require(len(staged)==int(row['files']),'staging contents changed')
            relatives.extend(staged)
        require(len(relatives)==expected,'unexpected staging size')
        plan=guard.plan(base,sorted(relatives))
        bound=[export_check(base,item,reference) for item in plan['items']]
        proof=dict(head=git('rev-parse','HEAD').decode().strip(),frozen=BASE,script=SIGN,objects=bound)
        check=guard.receipt('A',plan,'Prior staging inventory and completed exports, verified against tracked byte copies',proof)
        plans.append(dict(manifest=plan,receipt=check,batch=guard.seal(plan),logical=sum(q['size'] for q in plan['items']),
                          allocated=sum(q['blocks']*512 for q in plan['items'])))
        for record in extra['local_records']:
            if record['path'] in {str(base/r) for r in relatives}:
                record['class_']='proven export duplicate A. Further checks required'
    return dict(before=before,retained=retained,reviews=extra,branch=git('branch','--show-current').decode().strip(),
                machine='Darwin local',guard=guard.GUARD,plans=plans)


def metadata():
    obj=read(LOG/'history-A.json')
    require(obj['guard']==guard.GUARD and len(obj['plans'])==4 and
            [p['manifest']['root'] for p in obj['plans']]==[str(p) for p in (TMP,TMP,*REVIEWS)] and
            sorted(item['rel'] for group in obj['plans'][:2] for item in group['manifest']['items'])==exact_names(),
            'manifest changed')
    for group in obj['plans']:
        m=group['manifest']
        q=group['receipt']
        require(q['proof']['script']==SIGN and group['batch']==q['batch']==guard.seal(m)
                and q['seal']==guard.seal({k:v for k,v in q.items() if k!='seal'})
                and q['evidence']==guard.seal(q['proof']), 'A tamper')
    return obj


def retained_set(items):
    """All project worktrees and all private receipts. Independently recompute the retained graph."""
    roots=[Path(s[9:]) for s in git('worktree','list','--porcelain').decode().splitlines()
           if s.startswith('worktree ') and Path(s[9:]).is_dir()]+[AUDIT]
    require(ROOT in roots and all(r.resolve()==r and r!=TMP for r in roots),'bad worktree')
    ids=set()
    refs=[]
    targets={x['rel'] for x in items if '/' not in x['rel']}
    candidates={(x['dev'],x['ino']):x['rel'] for x in items}
    roots.extend([*REVIEWS,Path.home()/'.dpm214'])
    keys={(x['dev'],x['ino']) for x in items}
    symlinks=[]
    leaves=[]
    def reject(err):
        raise err
    for base in roots:
        for d, dirs,files in os.walk(base,followlinks=False,onerror=reject):
            for f in dirs+files:
                p=Path(d)/f
                st=p.lstat()
                if base in REVIEWS and candidates.get((st.st_dev,st.st_ino))==str(p.relative_to(base)):continue
                ids.add((st.st_dev,st.st_ino))
                if stat.S_ISLNK(st.st_mode):
                    canonical=p.resolve(strict=False)
                    symlinks.append([str(p),str(canonical)])
                    require(not (canonical==TMP or TMP in canonical.parents),'project links to tmp')
                    if canonical.exists():
                        u=canonical.stat()
                        ids.add((u.st_dev,u.st_ino))
                elif stat.S_ISREG(st.st_mode) and base not in [AUDIT,*REVIEWS] and '.git' not in p.parts:
                    if p.suffix in ('.py','.sh','.sql','.yaml','.toml','.cfg','.ipynb'):
                        text=p.read_bytes()
                        if re.search(rb'dpm21[45]-|dpm\{.*?\}-|dpm-v21[69]-review',text) and p!=Path(__file__).resolve():
                            if p==ROOT/'tests/test_guard_v223.py' and sha256(text).hexdigest()==(
                                '235e7a712763dcb4a4d7d5c16aa8f16852778c534aca468e2d495e51723b6917'):
                                continue  # reviewed synthetic file names only
                            refs.append(str(p))
                    if f.startswith(('v214_','v215_')) and p.suffix=='.json':
                        leaves.append([str(p),evidence(p)])
    # Direct aliases in the scoped local temporary parent. No other account's payload is opened.
    for p in TMP.iterdir():
        t=p.lstat()
        if stat.S_ISLNK(t.st_mode) and t.st_uid==os.getuid():
            u=p.resolve(strict=False)
            if u.name in targets or any(base in u.parents for base in REVIEWS):refs.append(str(p))
    require(not refs and not keys.intersection(ids),'potential project alias or usage '+str(refs))
    # Read all retained aggregates afresh by paths from the frozen tree, independently of A.
    files={}
    for p in git('ls-tree','-r','--name-only',BASE,'results/summary').decode().splitlines():
        if re.fullmatch(r'results/summary/v21[4-9]_[A-Za-z0-9_]+\.json',p):
            raw=signed(p)
            expected=sha256(raw).hexdigest()
            require(evidence(ROOT/p)==expected,'working export changed')
            files[p]=expected
    require(all(q['sha'] in files.values() for q in items), 'absent backup')
    return ids,dict(roots=[str(p) for p in roots],n_identity=len(ids),symlinks=symlinks,
                    aliases=refs,adopted=files,preserved=leaves,script=SIGN,tree=BASE,
                    working=git('rev-parse','HEAD').decode().strip())


def confined(destination,originals,retained,negative=False):
    """Fresh process. Restrict filesystem reads, including all aliases. Prove the denials."""
    profile=['(version 1)','(allow default)','(deny network*)',
             '(deny file-read* (subpath "/private/tmp") (subpath "/tmp") (subpath "/System/Volumes/Data/private/tmp"))',
             '(deny file-read* (subpath '+json.dumps(str(Path.home()))+'))',
             '(allow file-read* (subpath '+json.dumps(str(destination))+'))',
             '(deny file-write* (require-not (subpath '+json.dumps(str(destination))+')))']
    for path in retained:
        profile.append('(allow file-read* (literal '+json.dumps(str(ROOT/path))+'))')
    required=destination/'v223_history_pack.json'
    if negative:
        profile.append('(deny file-read* (literal '+json.dumps(str(required))+'))')
    runner=['/usr/bin/sandbox-exec','-p','\n'.join(profile),sys.executable,'-I','-B']
    env={**os.environ,'TMPDIR':str(destination),'MPLCONFIGDIR':str(destination/'matplotlib'),
         'XDG_CACHE_HOME':str(destination/'runtime')}
    def call(args):
        return subprocess.run(runner+args,cwd=destination,env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    check=call(['-c',"""import sys
for p in sys.argv[1:]:
    try:
        with open(p,'rb') as f:f.read(1)
    except PermissionError:continue
    except FileNotFoundError:continue
    raise SystemExit('visible input '+p)
print(len(sys.argv)-1)
""",*originals,str(ROOT/'results/summary/v223_history_pack.json')])
    require(check.returncode==0,'candidate not hidden '+check.stderr.decode()[:300])
    ran=call(['v223-history.py','verify','--pack','v223_history_pack.json'])
    if negative:
        require(ran.returncode!=0 and b'PermissionError' in ran.stderr and b'v223_history_pack.json' in ran.stderr,
                'intentional missing pack not detected '+ran.stderr.decode()[:350])
        return dict(denied=int(check.stdout),hidden_error='PermissionError',
                    profile=sha256(runner[2].encode()).hexdigest())
    require(ran.returncode==0,'retained pack read failed '+ran.stderr.decode()[:400])
    evidence_data=json.loads(ran.stdout)
    standard=read(AUDIT/'history/cold-final/cold-read.json')
    require(evidence_data==standard,'historical replay drift')
    checked={}
    for v in TABLES:
        run=call([f'scripts/v{v}-tables.py'])
        require(run.returncode==0,'table replay '+run.stderr.decode()[:200])
        r=f'reports/v{v}_science_tables.md'
        require((destination/r).read_bytes()==signed(r),'table reproduction mismatch')
        checked[r]=evidence(destination/r)
    return dict(denied=int(check.stdout),readback=evidence_data,tables=checked,
                profile=sha256(runner[2].encode()).hexdigest())


def replay(label):
    obj=metadata()
    items=[item for group in obj['plans'] for item in group['manifest']['items']]
    _,graph=retained_set(items)
    dest=LOG/label
    dest.mkdir(mode=0o700)
    (dest/'results/summary').mkdir(parents=True)
    (dest/'reports').mkdir()
    (dest/'scripts').mkdir()
    # Immutable local snapshots only of the code, not duplicating every public JSON.
    for k in ('scripts/v223-history.py','results/summary/v223_history_pack.json',
              *(f'scripts/v{v}-tables.py' for v in TABLES)):
        path=dest/(k if '-tables.py' in k else Path(k).name)
        body=(ROOT/k).read_bytes()
        if not k.startswith(('scripts/v223','results/summary/v223')):
            require(body==signed(k),'changed reader')
        path.write_bytes(body)
        path.chmod(0o400)
    for p in graph['adopted']:
        (dest/p).symlink_to(ROOT/p)
    originals=[]
    for group in obj['plans']:
        r=Path(group['manifest']['root'])
        aliases=(TMP,Path('/tmp'),Path('/System/Volumes/Data/private/tmp')) if r==TMP else (r,)
        originals.extend(str(x/q['rel']) for x in aliases for q in group['manifest']['items'])
    negative=confined(dest,originals,graph["adopted"],True)
    positive=confined(dest,originals,graph["adopted"])
    proof=dict(guard=guard.GUARD,script=SIGN,start=state(),plan=evidence(LOG/'history-A.json'),
               retained=graph,hidden=negative,success=positive,groups=[g['batch'] for g in obj['plans']],
               note='Local P1 and Mac staging isolation only. P2/P3 server proof required independently.')
    stamp(dest/'result.json',proof)
    return positive


if __name__=='__main__':
    setup()
    if sys.argv[1:]==['A']:
        account=archive()
        stamp(LOG/'history-A.json',account)
        print([(len(g['manifest']['items']),g['logical'],g['allocated']) for g in account['plans']])
    elif sys.argv[1:]==['B']:
        print(replay('retained-B'))
    else: raise SystemExit('Select A or B. No removal action.')
