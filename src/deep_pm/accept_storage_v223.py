"""Private PScratch checks for the transient picked-key projection only.

A binds source regeneration and inventory; B is a separate dependency and
candidate-absent replay; dry and C recheck activity in fresh Slurm processes.
No default mutation, no wildcard removal, no implicit retry. Keep all signed
indices and their immutable parents. Never apply this to historical files.
"""
import ctypes
import fcntl
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import stat
import subprocess
import sys
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor

from . import accept_guard_v223 as guard
from .accept_guard_v223 import require, seal

SELF=Path(__file__)
CODE=hashlib.sha256(SELF.read_bytes()).hexdigest()
RELEASE='83bcffaa47fc3a3d709cdef079d667d6f3b52e6932fe8413bec2f8b23810758b'
KEYS='v2.23/keymap'
KEYFILE=re.compile(r'v2\.23/keymap/part=(?:[0-9]|[12][0-9]|3[01])/data_(?:0|[1-9][0-9]*)\.parquet')
SETS=('pilot','rest')
SQL='select physical_id,origin,key_id,hash(origin)%32 as part from srcdb.picked'


def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(4*2**20),b''):
            h.update(chunk)
    return h.hexdigest()


def read(path):
    return json.loads(path.read_text())


def protected_file(path):
    s=path.lstat()
    require(stat.S_ISREG(s.st_mode) and s.st_uid==os.getuid() and s.st_nlink==1 and
            not s.st_mode&0o022 and path.resolve()==path,'unsafe receipt')
    return path


def write(path,payload):
    """Write a new receipt only. Never overwrite a previous operation."""
    with path.open('xb') as f:
        f.write(guard.encoded(payload)+b'\n')
        f.flush()
        os.fsync(f.fileno())


def sealed(path,obj):
    write(path,dict(body=obj,sha=seal(obj),code=CODE,guard=guard.GUARD))


def record(path):
    z=read(protected_file(path))
    require(z['code']==CODE and z['guard']==guard.GUARD and z['sha']==seal(z['body']),
            'audit artifact or implementation changed')
    return z['body']


def describe(path):
    s=path.stat()
    return [s.st_dev,s.st_ino,s.st_uid,s.st_size,s.st_mtime_ns,s.st_ctime_ns,s.st_mode,s.st_nlink]


def inspect_names(base):
    root=base/KEYS
    require(root.resolve()==root and root.is_dir(),'bad key root')
    require({p.name for p in root.iterdir()}=={'part='+str(i) for i in range(32)},'unexpected partition tree')
    names=[]
    for i in range(32):
        d=root/f'part={i}'
        require(d.resolve()==d and d.is_dir() and d.stat().st_uid==os.getuid(),'unsafe key partition')
        for f in sorted(d.iterdir()):
            rel=f.relative_to(base).as_posix()
            require(KEYFILE.fullmatch(rel) and f.is_file() and not f.is_symlink(),'unknown key projection file')
            names.append(rel)
    return names


def inventory_part(path):
    links=[]
    suspect={}
    cells={}
    families={}
    large=[]
    count=0
    with gzip.open(path,'rb') as f:
        for raw in f:
            q=json.loads(raw)
            rel,mode,uid,dev,ino,links_n,logical,allocated,mtime,ctime,target,resolved,kind=q
            count+=1
            if stat.S_ISDIR(mode):
                continue
            if target is not None:
                links.append((rel,resolved))
            bucket='evidence/unknown'
            leaf=rel.rsplit('/',1)[-1]
            low=leaf.lower()
            if KEYFILE.fullmatch(rel):
                bucket='key projection'
            elif low.endswith(('.wal','.lock','.journal','-wal','-journal','-shm')):
                bucket='protected recovery state'
            elif 'duckdb_temp_storage' in low or 'spill' in low:
                bucket='possible spill'
            elif low.endswith(('.tmp','.part','.partial','.pending','.temp')):
                bucket='possible intermediate'
            elif low.endswith('.pyc'):
                bucket='possible runtime cache'
            elif kind=='protected':
                bucket='protected runtime or final'
            elif kind=='source_or_evidence':
                bucket='protected evidence or input'
            if links_n==1 and stat.S_ISREG(mode) and uid==os.getuid():
                # Rank individually allocated objects. Shared hard links remain
                # in the raw census, never counted as direct savings.
                parts=rel.split('/')
                parent='/'.join(parts[:min(len(parts)-1,2)]) or '.'
                fam=families.setdefault((parent,bucket),[0,0,0,0,''])
                fam[0]+=1
                fam[1]+=allocated
                fam[2]+=logical
                if allocated>fam[3]:
                    fam[3:]=[allocated,rel]
                if logical>=128*2**20:
                    large.append([rel,logical,allocated])
            key=(rel.split('/')[0],bucket)
            totals=cells.setdefault(key,[0,0,0])
            totals[0]+=1
            totals[1]+=allocated
            totals[2]+=logical
            if bucket.startswith('possible'):
                x=suspect.setdefault((bucket,'/'.join(rel.split('/')[:3])),[0,0,''])
                x[0]+=1
                x[1]+=allocated
                x[2]=rel
    return dict(path=path.name,n=count,sha=sha(path),aliases=links,
                categories=[[a,b,*row] for (a,b),row in cells.items()],large=large,
                families=[[a,b,*row] for (a,b),row in families.items()],
                investigate=[[a,b,*row] for (a,b),row in suspect.items()])


def inspect_inventory(base):
    data={}
    for loc in ['scratch','home']:
        d=base/('v2.23/private_inventory_'+loc)
        meta=read(d/'inventory.json')
        expected=base if loc=='scratch' else Path.home().resolve(strict=True)/'projects/deep-proper-motion'
        require(expected==Path(meta['root']),'inventory scope')
        # Concurrent receipts outside the audited tree may have changed
        # during the first enumeration. Keep those paths and review them.
        require(not any(KEYS in str(msg) for msg in meta['errors']),'unreadable key interval')
        with ProcessPoolExecutor(max_workers=min(8,int(os.environ['NCPU']))) as ex:
            parts=list(ex.map(inventory_part,sorted(d.glob('paths*.jsonl.gz'))))
        require(sum(x['n'] for x in parts)==meta['total'][3],'incomplete inventory')
        data[loc]=dict(root=str(expected),parts=parts,retained_errors=meta['errors'],stamp=sha(d/'inventory.json'))
    old=base/'v2.16/private_storage.json'
    data['prior_sha']=sha(old) if old.is_file() else None
    return data


def overview(census):
    buckets=defaultdict(lambda:[0,0,0,0,''])
    possible=defaultdict(list)
    cases=[]
    for loc in ('scratch','home'):
        for z in census[loc]['parts']:
            for rel,logical,allocated in z['large']:
                possible[(logical,rel.rsplit('/',1)[-1])].append([loc,rel,allocated])
            for parent,reason,n,alloc,size,biggest,path in z['families']:
                q=buckets[(loc,parent,reason)]
                q[0]+=n
                q[1]+=alloc
                q[2]+=size
                if biggest>q[3]:
                    q[3:]=[biggest,path]
            cases.extend([[loc,*row] for row in z['investigate']])
    families=[[loc,parent,reason,*row] for (loc,parent,reason),row in buckets.items()]
    groups=[[size,leaf,rows] for (size,leaf),rows in possible.items() if len(rows)>1]
    return dict(families=sorted(families,key=lambda x:-x[4]),
                suspects=sorted(cases,key=lambda x:-x[4]),same_name_size=sorted(groups,reverse=True),
                scope='Single-link owned files. Names, quantity and size alone do not prove removability.')


def survey(base,audit,job):
    census=inspect_inventory(base)
    sealed(audit/('census-'+job+'.json'),census)
    z=overview(census)
    sealed(audit/('survey-'+job+'.json'),z)
    print('By allocated bytes: location, family, class, files, allocated, logical, largest, sample')
    for q in z['families'][:60]:
        print('FAMILY',*q)
    print('By object count')
    for q in sorted(z['families'],key=lambda r:-r[3])[:20]:
        print('MANY',*q)
    for q in z['suspects'][:30]:
        print('REVIEW',*q)
    for size,leaf,rows in z['same_name_size'][:20]:
        print('POSSIBLE_COPY',size,leaf,len(rows),rows[:3])
    print('SURVEY_OK',job,len(z['families']),len(z['suspects']),len(z['same_name_size']))


def terminal(w,job):
    jobs={a[0]:a for a in (s.split() for s in (w/'private_jobs.txt').read_text().splitlines()) if a}
    require(job in jobs and 'storage' in jobs[job],'unknown storage job')
    indices={k for k,v in jobs.items() if 'index' in v}
    known={}
    for line in protected_file(w/(job+'.acct')).read_text().splitlines():
        key,name,state,restart=line.split('|')[:4]
        if key in indices:
            require(state.split()[0] in ('COMPLETED','CANCELLED','TIMEOUT','FAILED','NODE_FAIL','OUT_OF_MEMORY')
                    and not int(restart or 0),'unresolved index job')
            known[key]=[name,state,restart]
    require(indices==known.keys() and any(z[1]=='COMPLETED' for z in known.values()),'no successful index producer')
    return known


def source_check(base,all_names):
    """Replay a stable hash sample and compare partition multisets, retaining only signatures."""
    import duckdb
    old=base/'v2.7/main-production'
    release=base/'v2.12/release.json'
    dbfile=old/'closure/master.duckdb'
    require(sha(release)==RELEASE and sha(old/'master_catalogue.json')==
            read(base/'v2.9/release.json')['parent_manifest'],'parent binding changed')
    def stats(q):
        return f"""SELECT part::INTEGER, count(*),sum(h),bit_xor(h),min(key_id),max(key_id),
             list(h ORDER BY h) FILTER(WHERE key_id%100003=17)
             FROM (SELECT part, key_id, hash(physical_id,origin,key_id) h FROM ({q}) s) t
             GROUP BY 1 ORDER BY 1"""
    with duckdb.connect() as db:
        db.execute('SET threads='+str(min(int(os.environ['NCPU']),16)))
        db.execute("SET memory_limit='18GB'; SET max_temp_directory_size='6GiB'")
        db.execute('SET temp_directory=?',[os.environ['TMPDIR']])
        db.execute("ATTACH '"+str(dbfile).replace("'","''")+"' AS srcdb (READ_ONLY)")
        parent=db.sql(stats(SQL)).fetchall()
        db.read_parquet([str(base/n) for n in all_names],hive_partitioning=True).create_view('stage')
        require(not db.sql('select 1 from stage where hash(origin)%32<>part limit 1').fetchall(),'wrong shard')
        stage=db.sql(stats('select * from stage')).fetchall()
        require(stage==parent and len(stage)==32 and all(row[-1] for row in stage),'recreated keys differ')
        return dict(source=str(dbfile),identity=describe(dbfile),sql=SQL,version=duckdb.__version__,
                    sample_size=sum(len(row[-1]) for row in stage),aggregate=seal(parent),
                    rows=[row[1] for row in stage])


def assemble(base,names):
    groups=[names[i::8] for i in range(min(len(names),8))]
    with ThreadPoolExecutor(max_workers=8) as ex:
        plans=list(ex.map(lambda batch:guard.plan(base,batch),groups))
    items=[q for p in plans for q in p['items']]
    require(len(items)==len(names)==len({(q['dev'],q['ino']) for q in items}),'alias in key files')
    return sorted(items,key=lambda q:(q['size'],q['rel']))


def plans(base,items):
    return {k:dict(root=str(base),items=rows,guard=guard.GUARD) for k,rows in
            [('pilot',items[:1]),('rest',items[1:])]}


def provenance(base):
    w=base/'v2.23'
    script=SELF.with_name('accept_index_v223.py')
    check=sha(script)
    index=read(w/'receipts/index.json')['parts']
    require(len(index)==33 and SQL in script.read_text().lower(),'unexpected projection code')
    for i,v in enumerate(index):
        data=w/f'index/{i:02}.parquet'
        require(read(data.with_suffix('.json'))==v and data.stat().st_size==v['bytes']
                and v['signature'][0]==RELEASE and v['signature'][-1]==check and v['n'][3]==0,
                'unverified index receipt or code')
    require(sum(v['n'][0] for v in index)==902921192,'incomplete final index')
    return dict(index_receipt=sha(w/'receipts/index.json'),generator=check,
                keymap=sha(w/'keymap.json'),row_count=902921192)


def phase_a(base,audit,job,prior=None):
    w=base/'v2.23'
    require(not (audit/'A.json').exists(),'A already written')
    finished=terminal(w,job)
    origin=provenance(base)
    names=inspect_names(base)
    marker=read(w/'keymap.json')
    require(len(names)==marker['files'] and marker['inputs']==RELEASE and len(names)>=32,'projection marker')
    print('A: checking inventory and keymap projection',flush=True)
    if prior is not None:
        require(prior.isdigit(),'invalid survey id')
        inv=audit/('census-'+prior+'.json')
        storage=record(inv)
        for loc in ('scratch','home'):
            d=w/('private_inventory_'+loc)
            require(sha(d/'inventory.json')==storage[loc]['stamp'],'survey scope updated')
            require(all(sha(d/t['path'])==t['sha'] for t in storage[loc]['parts']),'survey inventory updated')
    else:
        storage=inspect_inventory(base)
        inv=audit/('census-'+job+'.json')
        sealed(inv,storage)
    hist=sorted((q for loc in ['scratch','home'] for p in storage[loc]['parts'] for q in p['investigate']),
                key=lambda x:-x[3])
    print('Unproven historical candidates retained',hist[:20],flush=True)
    regenerated=source_check(base,names)
    items=assemble(base,names)
    inp=dict(version='v2.23',producer=finished,indices=origin,
             reproducible=regenerated,inventory=seal(storage),
             purpose='Only temporary (physical_id,origin,key_id) ordering from signed picked. '
                     'Recover by recorded query partitioning by part in fresh storage. '
                     'Covers every legacy pick, including identities later excluded from J.')
    batches=plans(base,items)
    checks={k:guard.receipt('A',p,'signed completed index, replayed picked multiset and deterministic subset',
                            {**inp,'objects':len(p['items'])}) for k,p in batches.items()}
    sealed(audit/'A.json',dict(checks=checks,plans=batches,evidence=inp,census=inv.name))
    print('A_OK',len(items),sum(t['blocks']*512 for t in items),flush=True)

def no_alias(pathname,base):
    target=Path(pathname)
    keys=base/KEYS
    require(target not in (base,keys.parent,keys) and target not in base.parents and
            keys not in target.parents,'alias intersects temporary projection')


def recheck_aliases(base,census):
    # The scratch inventory may have been taken before an origin finished.
    # Use fresh metadata for any new or replaced wrapper links, including HOME.
    for loc in ('scratch','home'):
        root=Path(census[loc]['root'])
        for part in census[loc]['parts']:
            for rel,recorded in part['aliases']:
                no_alias(recorded,base)
                path=root/rel
                if path.is_symlink():
                    no_alias(path.resolve(),base)
    for path in (base,base/'v2.23',Path.home()/'projects/deep-proper-motion'):
        for f in path.iterdir():
            if f.is_symlink():
                no_alias(f.resolve(),base)
    for root,dirs,files in os.walk(base/'v2.23',followlinks=False):
        for name in dirs+files:
            f=Path(root)/name
            if f.is_symlink():
                no_alias(f.resolve(),base)


def dependencies(base,census):
    """Independent static chase. Also test full absence in a new process below."""
    w=base/'v2.23'
    reg=protected_file(w/'release.json')
    require(sha(reg)==protected_file(w/'release.sha256').read_text().split()[0],'invalid release')
    paths=read(reg)['files']
    require(isinstance(paths,dict) and paths,'missing release graph')
    code={p.name:p for p in SELF.parent.glob('accept_*v223.py')}
    code['catalogue_v223.py']=SELF.with_name('catalogue_v223.py')
    require('accept_final_v223.py' in code,'missing cold implementation')
    for name,path in code.items():
        if name not in (SELF.name,'accept_index_v223.py','accept_guard_v223.py'):
            require('keymap' not in path.read_text().lower().replace('keymap.json',''),
                    'new query refers to key staging')
    recheck_aliases(base,census)
    files={str(reg):sha(reg),str(w/'release.sha256'):sha(w/'release.sha256')}
    for rel,digest in paths.items():
        p=base/rel
        require(not Path(rel).is_absolute() and '..' not in Path(rel).parts and
                re.fullmatch('[0-9a-f]{64}',digest),'unexpected receipt key')
        files[str(p)]=digest
    # Include production, external and application layers even if the top
    # record binds a nested manifest rather than its individual members.
    j=base/'v2.12'
    files[str(j/'release.json')]=RELEASE
    for rel,digest in read(j/'release.json')['inputs'].items():
        files[str(j/rel)]=digest
    for name,digest in read(j/'production/private_state_manifest.json')['files'].items():
        files[str(j/'production/delta'/name)]=digest
    for i,p in enumerate(read(w/'receipts/index.json')['parts']):
        files[str(w/f'index/{i:02}.parquet')]=p['sha']
    for i in range(4):
        f=j/f'production/reference/component-{i:04}/adopted.npz'
        files.setdefault(str(f),None)
    for rel in ['v2.11/release.json','v2.10/release.json','v2.9/release.json',
           'v2.9/adopted/v2.8/adoption/release.json','v2.9/adopted/v2.8/adoption/amendments.duckdb',
           'v2.7/main-production/closure/master.duckdb','v2.7/main-production/master_catalogue.json',
           'v2.7/main-production/closure/science-readback/key_partitions.json',
           'v2.4/joint/registration/private_full_coordinate_plan.json',
           'v2.9/adopted/v2.8/adoption/science/private_held_dr3.parquet','v2.9/private_eligible.parquet',
           'v2.9/adopted/v2.8/adoption/science/private_spectra.parquet',
           'v2.10/scope/scope.json','v2.23/private_sql.json','v2.23/receipts/index.json',
           'v2.23/receipts/motion.json','v2.23/private_motion.parquet']:
        files.setdefault(str(base/rel),None)
    for p in code.values():
        files[str(p)]=sha(p)
    def entry(pair):
        name,expected=pair
        f=Path(name)
        # All of these paths are on a retained layer, never a descendant
        # of the temporary projection. No old hierarchy is scheduled for removal.
        require('v2.23/keymap/' not in name,'closure consumes candidate')
        resolved=f.resolve(strict=True)
        no_alias(resolved,base)
        ident=describe(f)
        require(stat.S_ISREG(ident[6]),'not retained regular file')
        if f.suffix=='.json' and ident[3]<50*2**20:
            require('v2.23/keymap/' not in f.read_text(),'manifest consumes temporary projection')
            if expected is not None:
                require(sha(f)==expected,'retained signature changed '+f.name)
        return name,[str(resolved),expected,ident]
    with ThreadPoolExecutor(max_workers=8) as ex:
        retained=dict(ex.map(entry,files.items()))
    return retained


def _restrict(base,negative):
    """In the child only, Linux Landlock restricts reads before resetting Python."""
    import platform
    require(sys.platform=='linux' and platform.machine()=='x86_64','unsupported sandbox')
    libc=ctypes.CDLL(None,use_errno=True)
    def syscall(*argv):
        x=libc.syscall(*argv)
        if x<0:
            n=ctypes.get_errno()
            raise OSError(n,os.strerror(n))
        return x
    read_file=1<<2
    attr=ctypes.c_uint64(read_file)
    rule=syscall(444,ctypes.byref(attr),ctypes.sizeof(attr),0)
    class Entry(ctypes.Structure):
        _pack_=1
        _fields_=[('access',ctypes.c_uint64),('parent',ctypes.c_int32)]
    excluded=[base/KEYS]
    if negative:excluded.append(base/'v2.12/release.json')
    roots=['/usr','/lib','/lib64','/opt','/etc','/var','/sys','/proc','/dev','/tmp','/global','/run',
           str(Path.home()),str(Path(sys.executable).resolve().parents[1]),os.environ['TMPDIR']]
    # Only walk one directory level along each ancestor of an excluded file.
    # Never grant the base or its control children wholesale.
    for d in (base,base/'v2.23',base/'v2.12'):
        for p in d.iterdir():
            if p.name in ('v2.23','v2.12') or p.is_symlink():
                continue
            if p.is_file() or p.is_dir():
                roots.append(str(p))
    for item in sorted(set(roots)):
        p=Path(item).resolve()
        if not p.exists() or any(p==x or p in x.parents or x in p.parents for x in excluded):
            continue
        fd=os.open(p,os.O_PATH|os.O_NOFOLLOW)
        try:
            ent=Entry(read_file,fd)
            syscall(445,rule,1,ctypes.byref(ent),0)
        finally:
            os.close(fd)
    require(libc.prctl(38,1,0,0,0)==0,'unable to set no_new_privs')
    syscall(446,rule,0)
    os.close(rule)


def _witness(kind,method,probe):
    """An isolated launcher. No candidate descriptors survive exec."""
    base=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    require(KEYFILE.fullmatch(probe),'not an audited key')
    negative=kind=='negative'
    sentinel=base/'v2.12/release.json'
    if method=='landlock':
        _restrict(base,negative)
    for f in [base/probe]+([sentinel] if negative else []):
        try:
            with f.open('rb') as fp:
                require(method=='bwrap' and f==sentinel and fp.read(1)==b'','exclusion failed')
        except (PermissionError,FileNotFoundError):
            pass
    if not negative:
        require(sha(sentinel)==RELEASE,'required witness unavailable')
    print('NEGATIVE_MASKED' if negative else 'POSITIVE_MASKED',flush=True)
    os.execv(sys.executable,[sys.executable,'-B','-m','deep_pm.accept_final_v223','cold'])


def cold(base,audit,tag,probe=None):
    """Isolated B runs and unprivileged ordinary baseline / post-batch read."""
    exe=[sys.executable,'-B','-m','deep_pm.']
    negative=tag=='negative'
    def invoke(method):
        if method=='plain':
            cmd=exe[:-1]+[exe[-1]+'accept_final_v223','cold']
        else:
            cmd=exe[:-1]+[exe[-1]+'accept_storage_v223','_witness',tag,method,probe]
            if method=='bwrap':
                work=base/'v2.23'
                head=['bwrap','--die-with-parent','--ro-bind','/','/','--proc','/proc',
                      '--bind',os.environ['TMPDIR'],os.environ['TMPDIR'],
                      '--bind',str(work/'receipts'),str(work/'receipts'),
                      '--tmpfs',str(base/KEYS)]
                if negative:
                    head+=['--ro-bind','/dev/null',str(base/'v2.12/release.json')]
                cmd=head+['--']+cmd
        log=audit/(tag+'-'+os.environ['SLURM_JOB_ID']+'-'+method+'.log')
        trace=log.with_suffix('.access')
        if shutil.which('strace'):
            cmd=['strace','-f','-qq','-yy','-e','trace=open,openat','-o',str(trace)]+cmd
        with log.open('xb') as f:
            p=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT)
        output=log.read_text(errors='replace')
        return p.returncode,output,log,trace
    method='plain' if probe is None else 'landlock'
    rc,out,log,trace=invoke(method)
    if probe is not None:
        marker='NEGATIVE_MASKED' if negative else 'POSITIVE_MASKED'
        if marker not in out and shutil.which('bwrap'):
            method='bwrap'
            rc,out,log,trace=invoke(method)
        require(marker in out,'could not enforce exclusion, inspect '+log.name)
    seen={}
    if trace.exists():
        with trace.open(errors='replace') as lines:
            for row in lines:
                m=re.search(r'= \d+<([^>]+)>',row)
                if m and str(base) in m.group(1):
                    name=m.group(1)
                    no_alias(name,base) if not Path(name).is_dir() else None
                    seen[name]=seen.get(name,0)+1
        if not negative:
            require(str(base/'v2.12/release.json') in seen,'release read absent from trace')
    final=re.findall(r'^COLD_OK ([0-9a-f]{64})\s*$',out,flags=re.M)
    if negative:
        require(rc!=0 and not final,'hidden signed release did not fail cold run')
    else:
        require(rc==0 and len(final)==1,'cold test failed, inspect '+log.name)
    return dict(result=None if negative else final[0],method=method,rc=rc,
                log=log.name,sha=sha(log),access=sha(trace) if trace.exists() else None,
                read_count=len(seen),read_signature=seal(seen))

def snapshots(base):
    fs=os.statvfs(base)
    return dict(time_ns=time.time_ns(),bytes=fs.f_bavail*fs.f_frsize,inodes=fs.f_favail)


def exact_plan(base,p):
    require(p['guard']==guard.GUARD and p['root']==str(base) and p['items'],'invalid projection manifest')
    for q in p['items']:
        require(KEYFILE.fullmatch(q['rel']) and q['kind']=='file','wrong cleanup class')
        f=base/q['rel']
        require(f.resolve()==f and f.stat().st_nlink==1 and f.stat().st_uid==os.getuid(),
                'new key alias or owner')
        actual=guard.identity(f.lstat())
        require(all(actual[k]==q[k] for k in actual),'candidate identity changed')
        require(not f.stat().st_mode&0o077 or any(not parent.stat().st_mode&0o077
                for parent in (f.parent,base/KEYS,base/'v2.23')),'shared object')


def initial(base,audit,job):
    a=record(audit/'A.json')
    w=base/'v2.23'
    require(terminal(w,job)==a['evidence']['producer'] and provenance(base)==a['evidence']['indices'],
            'changed production')
    census=record(audit/a['census'])
    require(seal(census)==a['evidence']['inventory'],'changed inventory')
    return a,census


def phase_b(base,audit,job):
    require(not (audit/'B.json').exists(),'B already written')
    a,census=initial(base,audit,job)
    state=dependencies(base,census)
    protected={tuple(v[2][:2]) for v in state.values()}
    probe=a['plans']['pilot']['items'][0]['rel']
    names={item['rel'] for p in a['plans'].values() for item in p['items']}
    require(set(inspect_names(base))==names,'unexpected key set during B')
    for p in a['plans'].values():
        exact_plan(base,p)
        require(protected.isdisjoint((q['dev'],q['ino']) for q in p['items']),'protected candidate')
    print('B: cold baseline, hidden-release negative, entire projection absent',flush=True)
    before=cold(base,audit,'baseline')
    refusal=cold(base,audit,'negative',probe)
    positive=cold(base,audit,'positive',probe)
    require(positive['result']==before['result'] and positive['method']==refusal['method'],
            'replay difference or mismatched exclusion method')
    require(state==dependencies(base,census),'retained graph changed')
    path=audit/('graph-'+job+'.json')
    sealed(path,state)
    proof=dict(graph=seal(state),graph_file=path.name,paths=len(state),tested_missing=seal(sorted(names)),
               before=before,negative=refusal,positive=positive)
    checks={k:guard.receipt('B',p,'reverse closure; fresh-process private projection masked; negative control detected',
                            proof) for k,p in a['plans'].items()}
    sealed(audit/'B.json',dict(checks=checks,evidence=proof))
    print('B_OK',len(state),before['result'],positive['method'],positive['read_count'],flush=True)


def only_self(lines,job):
    jobs=[row.split('|') for row in lines.splitlines() if row.strip()]
    require(len(jobs)==1 and len(jobs[0])==4 and jobs[0][0]==job and
            jobs[0][1]=='dpm223-storage' and jobs[0][2]=='RUNNING','unknown or competing job')
    return jobs


def scheduler(w,job):
    time0=int(protected_file(w/(job+'.checked')).read_text().strip())
    snapshot=only_self(protected_file(w/(job+'.queue')).read_text(),job)
    try:
        q=subprocess.run(['squeue','-rh','-u',os.environ['USER'],'-o','%i|%j|%T|%Z'],
                         capture_output=True,text=True,timeout=15)
        if q.returncode==0:
            return dict(live=only_self(q.stdout,job),snapshot=snapshot,asof=time.time_ns())
    except (OSError,subprocess.TimeoutExpired):
        pass
    require(0<=time.time()-time0<240,'no current scheduler evidence')
    return dict(snapshot=snapshot,asof=time0*10**9)


def usage(base,p):
    wanted={(q['dev'],q['ino']) for q in p['items']}
    paths=0
    processes=0
    for proc in Path('/proc').iterdir():
        if not proc.name.isdigit():
            continue
        try:
            if proc.stat().st_uid!=os.getuid():
                continue
            processes+=1
            for fd in (proc/'fd').iterdir():
                try:
                    s=fd.stat()
                except FileNotFoundError:
                    continue
                paths+=1
                require((s.st_dev,s.st_ino) not in wanted,'open candidate handle')
            require(str(base/KEYS)+'/' not in (proc/'maps').read_text(errors='replace'),'mapped candidate')
            require('/keymap/' not in (proc/'cmdline').read_text(errors='replace'),'key consumer process')
        except (FileNotFoundError,ProcessLookupError):
            continue
    require(processes and paths,'process snapshot unavailable')
    locks=Path('/proc/locks').read_text()
    for major,minor,ino in re.findall(r'\b([0-9A-Fa-f]+):([0-9A-Fa-f]+):(\d+)',locks):
        require((os.makedev(int(major,16),int(minor,16)),int(ino)) not in wanted,'locked candidate')
    mounts=Path('/proc/self/mountinfo').read_text()
    require(str(base/KEYS) not in mounts,'unexpected key mount')
    return dict(processes=processes,descriptors=paths,locks=seal(locks),mounts=seal(mounts))


def current(base,audit,job,groups):
    a,census=initial(base,audit,job)
    b=record(audit/'B.json')
    graph=dependencies(base,census)
    require(seal(graph)==b['evidence']['graph'] and graph==record(audit/b['evidence']['graph_file']),
            'new root, code or retained references')
    p={k:a['plans'][k] for k in groups}
    remaining={t['rel'] for plan in a['plans'].values() for t in plan['items']}
    if groups==['rest']:
        pilot=record(audit/'post-pilot.json')
        require(pilot['after']['result']==b['evidence']['before']['result']
                and pilot['batch']==seal(a['plans']['pilot'])
                and sha(audit/'pilot.jsonl')==pilot['journal'],'pilot not closed')
        remaining-={q['rel'] for q in a['plans']['pilot']['items']}
    require(set(inspect_names(base))==remaining,'unapproved change in staging area')
    for plan in p.values():
        exact_plan(base,plan)
    protected={tuple(v[2][:2]) for v in graph.values()}
    return a,b,protected


def checkpoint(base,audit,job,k,a,b,protected):
    p=a['plans'][k]
    prior=a['checks'][k],b['checks'][k]
    inputs=dict(graph=b['evidence']['graph'],active=usage(base,p),now=snapshots(base),
                schedule=scheduler(base/'v2.23',job),implementation=CODE,
                source=describe(Path(a['evidence']['reproducible']['source'])))
    require(inputs['source']==a['evidence']['reproducible']['identity'],'source changed')
    c=guard.receipt('C',p,'same roots and files; retained graph, Slurm, processes, handles and locks checked',
                    inputs)
    checks=[*prior,c]
    options=dict(protected=protected,active=False,journal=audit/(k+'.jsonl'))
    dry=guard.run(base,p,checks,**options)
    return checks,options,dry


def counts(dry):
    return {k:dry[k] for k in ['batch','count','logical','allocated','journal']}


def dry_run(base,audit,job):
    require(not (audit/'dry.json').exists(),'dry receipt exists')
    a,b,protected=current(base,audit,job,list(SETS))
    work={}
    for k in SETS:
        checks,_,dry=checkpoint(base,audit,job,k,a,b,protected)
        work[k]=dict(checks=checks,dry=dry)
        print('DRY',k,counts(dry),flush=True)
    sealed(audit/'dry.json',work)


def execute(base,audit,job,k,token):
    require(k in SETS and re.fullmatch('[0-9a-f]{64}',token),'explicit approved batch fingerprint required')
    require(not (audit/(k+'.jsonl')).exists(),'journal exists, inspect independently')
    prev=record(audit/'dry.json')[k]
    require(prev['dry']['batch']==token,'dry receipt not selected')
    a,b,protected=current(base,audit,job,[k])
    p=a['plans'][k]
    require(seal(p)==token,'whitelist mismatch')
    checks,opts,dry=checkpoint(base,audit,job,k,a,b,protected)
    require(counts(dry)==counts(prev['dry']) and checks[:2]==prev['checks'][:2],'different from scheduled dry run')
    evidence=dict(rehearsal=dry,checks=checks,live=scheduler(base/'v2.23',job),
                  activity=usage(base,p),before=snapshots(base))
    sealed(audit/('C-'+k+'-'+job+'.json'),evidence)
    actual=guard.run(base,p,checks,execute=True,dry=dry,**opts)
    require(counts(actual)==counts(dry) and not actual['dry_run'],'mismatched action receipt')
    log=opts['journal']
    records=[json.loads(z) for z in log.read_text().splitlines()]
    require(records[-1]['state']=='complete' and records[-1]['batch']==token and
            sum(r['state']=='removed' for r in records)==actual['count'],'operation incomplete')
    print('ACTION',k,counts(actual),'checking cold read',flush=True)
    after=cold(base,audit,'post-'+k)
    require(after['result']==b['evidence']['before']['result'],'stop: post-cleanup cold read differs')
    graph=dependencies(base,record(audit/a['census']))
    require(seal(graph)==b['evidence']['graph'],'stop: retained graph changed')
    require(not any(os.path.lexists(base/q['rel']) for q in p['items']),'name unexpectedly returned')
    sealed(audit/('post-'+k+'.json'),dict(batch=token,actual=actual,journal=sha(log),
           before=evidence['before'],after=after,fs=snapshots(base)))
    print('POST_OK',k,after['result'],snapshots(base),flush=True)


def main(args):
    os.umask(0o077)
    job=os.environ.get('SLURM_JOB_ID','')
    require(job.isdigit() and sys.platform=='linux','private NERSC allocation required')
    base=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    w=base/'v2.23'
    require(w.resolve()==w and (w/'run').resolve()==Path.cwd() and w.stat().st_uid==os.getuid(),
            'unverified project or runtime root')
    if len(args)==4 and args[0]=='_witness':
        _,tag,method,probe=args
        require(tag in ('negative','positive') and method in ('landlock','bwrap'),'invalid cold witness')
        _witness(tag,method,probe)
        return
    audit=w/'private_storage'
    audit.mkdir(mode=0o700,exist_ok=True)
    require(audit.resolve()==audit and audit.stat().st_uid==os.getuid() and
            not audit.stat().st_mode&0o077,'unverified evidence directory')
    lock=os.open(audit/'gate.lock',os.O_RDWR|os.O_CREAT|os.O_NOFOLLOW,0o600)
    try:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if args==['survey']:
            survey(base,audit,job)
        elif args[:1]==['A'] and len(args)<=2:
            phase_a(base,audit,job,*args[1:])
        elif args==['B']:
            phase_b(base,audit,job)
        elif args==['dry']:
            dry_run(base,audit,job)
        elif len(args)==3 and args[0]=='C':
            execute(base,audit,job,args[1],args[2])
        else:
            raise guard.Refused('inspect ledger; specify survey, A [survey-id], B, dry or C <pilot|rest> <digest>')
    finally:
        os.close(lock)


if __name__=='__main__':
    main(sys.argv[1:])
