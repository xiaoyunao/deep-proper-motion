"""Independent B replay on Linux sites without an available filesystem sandbox.

No cleanup operation. A fresh interpreter receives an explicit allow-list of
retained data, rejects out-of-map Python opens, and exits unsuccessfully if a
required input is hidden. An independent syscall trace checks actual successful
native opens. This is evidence about these commands, not a general sandbox.
"""
import fcntl
import os
from pathlib import Path
import re
import runpy
import shutil
import subprocess
import sys
import time

from . import accept_storage_v223 as gate
from . import accept_guard_v223 as guard
from .accept_guard_v223 import require,seal


NEEDED='v2.12/release.json'
ENTRY='v2.23/release.json'
REQUIRED=[ENTRY,NEEDED,'v2.23/index/32.parquet','v2.23/private_motion.parquet',
          'v2.23/private_quality_frozen.parquet','v2.12/production/delta/motion.parquet',
          'v2.23/private_cluster_response.npy']
EXTRA=['v2.23/private_queries.json','v2.23/private_examples.parquet','v2.23/private_wrap.parquet',
       'v2.23/receipts/cold.json','v2.12/private_result.parquet']
LIB=['v2.23/run','v2.4/code','v2.2/runtime','v2.3/release-85e7040/src']


def mapping(base,graph,hidden):
    """Check all retained paths and every resolved alias against the excluded tree."""
    names=set()
    for p in list(graph)+[str(base/q) for q in EXTRA]:
        names.add(p)
        names.add(str(Path(p).resolve(strict=True)))
    require(all(str(base/p) in names for p in REQUIRED),'missing signed dependency')
    denied=sorted(set(str(Path(t).resolve(strict=True)) for t in hidden))
    require(denied and all(str(base)+'/' in p for p in denied),'empty or external exclusions')
    require(not any(p in names or any(x.startswith(p+'/') for x in names) for p in denied),
            'hidden input is in the retention map')
    # Only program code and runtime dependencies, never arbitrary project folders.
    libs=[str((base/x).resolve()) for x in LIB]
    runtime=[p for p in libs if p.startswith(str(base)+'/')]
    require(not any(p.startswith(r+'/') or p==r for p in denied for r in runtime),
            'candidate is part of the active environment')
    tmp=os.path.realpath(os.environ['TMPDIR'])
    require(tmp.startswith(str(base/'v2.23/tmp')+'/') and os.path.basename(tmp)==os.environ['SLURM_JOB_ID'],
            'temporary root is not isolated to this job')
    return dict(root=str(base),retained=sorted(names),runtime=runtime,denied=denied,tmp=tmp)


class ReadMap:
    def __init__(self,manifest,negative):
        self.root=manifest['root']
        self.allow=set(manifest['retained'])
        self.libraries=tuple(p+'/' for p in manifest['runtime'])
        self.scratch=manifest['tmp']+'/'
        self.blocked=manifest['denied']
        self.required=self.root+'/'+NEEDED
        self.negative=negative
        self.started=False

    def classify(self,name):
        if self.negative and name==self.required:
            return 'missing'
        if any(name==q or name.startswith(q+'/') for q in self.blocked):
            return 'excluded'
        if name in self.allow:
            return 'read'
        if name.startswith(self.scratch):
            return 'tmp'
        if name.startswith(self.libraries):
            return 'runtime'
        if name.startswith(self.root+'/') or name==self.root:
            return 'unknown'
        return 'external'

    def hook(self,event,args):
        if event!='open' or isinstance(args[0],int):
            return
        path,mode,flags=args
        name=os.path.realpath(os.fsdecode(path))
        role=self.classify(name)
        if role=='missing' and self.started:
            os.write(2,b'REQUIRED_RELEASE_OPEN_DENIED\n')
        if role in ('missing','excluded','unknown'):
            raise FileNotFoundError('Outside explicit retained input map',name)
        if role in ('read','runtime') and flags&(os.O_CREAT|os.O_WRONLY|os.O_RDWR|os.O_TRUNC|os.O_APPEND):
            raise PermissionError('Read-only path',name)


def launch(base,mapping_path,stamp,probe,negative):
    data=gate.read(gate.protected_file(mapping_path))
    require(data['root']==str(base) and seal(data)==stamp,'altered path map')
    access=ReadMap(data,negative)
    require(access.classify(str(probe))=='excluded','probe has not been omitted')
    sys.addaudithook(access.hook)
    try:
        with probe.open('rb'):
            raise guard.Refused('masked staging visible')
    except FileNotFoundError:
        pass
    print('MAPPED_COLD_START',flush=True)
    access.started=True
    sys.argv=['deep_pm.accept_final_v223','cold']
    runpy.run_module('deep_pm.accept_final_v223',run_name='__main__')


# -yy prints resolved file descriptor paths, including opens through absolute aliases.
OP=re.compile(r'^\s*(\d+)\s+(open(?:at2?)?|creat)\(')
RESUME=re.compile(r'^\s*(\d+)\s+<\.\.\. (open(?:at2?)?|creat) resumed>')
WRITE=re.compile(r'\bO_(?:CREAT|WRONLY|RDWR|APPEND|TRUNC|TMPFILE)\b')


def inspect_trace(stream,registry,allow_manifest):
    """Fail closed for incomplete traces, native bypass, or writes to retained files."""
    opens={}
    pending={}
    for raw in stream:
        m=OP.match(raw)
        if m:
            pid=m[1]
            if '<unfinished ...>' in raw:
                require(pid not in pending,'overlapping syscall')
                pending[pid]=raw.split('<unfinished ...>')[0]
                continue
        else:
            res=RESUME.match(raw)
            if not res:
                continue
            require(res[1] in pending,'unexpected syscall resumption')
            raw=pending.pop(res[1])+raw[res.end():]
        if re.search(r'\)\s+= -1\s',raw):
            continue
        hit=re.search(r'\)\s+= (\d+)<([^>]+)>',raw)
        require(hit is not None,'unresolved successful open')
        f=hit[2]
        if f==str(allow_manifest):
            require(not WRITE.search(raw),'modified read map')
            continue
        if not f.startswith('/'):
            continue
        role=registry.classify(f)
        if role in ('missing','excluded'):
            raise guard.Refused('native access to masked object')
        if role=='unknown':
            # CPython import and directory enumeration open parent directories.
            require('O_DIRECTORY' in raw and Path(f).is_dir(),'unregistered data open: '+f)
        if role in ('read','runtime','unknown'):
            require(not WRITE.search(raw) and 'creat(' not in raw,'write in audited footprint')
        if role=='read':
            opens[f]=opens.get(f,0)+1
    require(not pending,'incomplete access trace')
    required=[ENTRY] if registry.negative else REQUIRED
    require(all(registry.root+'/'+q in opens for q in required),'missing actual signed opens')
    return opens


def mapped_test(base,audit,job,doc,probe,negative):
    require(shutil.which('strace'),'no independent trace tool available')
    label='hide-required' if negative else 'retained'
    file=audit/(label+'-'+job+'.json')
    gate.write(file,doc)
    log=file.with_suffix('.log')
    trace=file.with_suffix('.access')
    require(not os.path.lexists(trace),'access ledger exists')
    cmd=['strace','-f','-qq','-s','4096','-yy','-e','trace=%file','-o',str(trace),
         sys.executable,'-B','-m',__name__ if __name__!='__main__' else 'deep_pm.accept_replay_v223',
         'witness',label,str(file),seal(doc),str(probe)]
    with log.open('xb') as fp:
        rc=subprocess.run(cmd,stdout=fp,stderr=subprocess.STDOUT).returncode
    output=log.read_text(errors='replace')
    require('MAPPED_COLD_START' in output,'did not start masked read: '+log.name)
    matches=re.findall(r'^COLD_OK ([0-9a-f]{64})\s*$',output,flags=re.M)
    if negative:
        require(rc!=0 and not matches and 'REQUIRED_RELEASE_OPEN_DENIED' in output,
                'hidden release did not stop replay at required read')
    else:
        require(rc==0 and len(matches)==1,'retained cold failed: '+log.name)
    with trace.open(errors='replace') as events:
        opens=inspect_trace(events,ReadMap(doc,negative),file)
    require(gate.read(file)==doc,'altered witness record')
    return dict(result=None if negative else matches[0],rc=rc,method='retained-map+strace',
                manifest=gate.sha(file),log=log.name,sha=gate.sha(log),access=gate.sha(trace),
                read_count=len(opens),read_signature=seal(opens))


def replay(base,audit,job):
    require(not (audit/'B.json').exists(),'B already written')
    a,census=gate.initial(base,audit,job)
    graph=gate.dependencies(base,census)
    protected={tuple(v[2][:2]) for v in graph.values()}
    probe=base/a['plans']['pilot']['items'][0]['rel']
    names={item['rel'] for p in a['plans'].values() for item in p['items']}
    require(set(gate.inspect_names(base))==names,'changed staging contents')
    for p in a['plans'].values():
        gate.exact_plan(base,p)
        require(protected.isdisjoint((q['dev'],q['ino']) for q in p['items']),'protected candidate')
    print('B: baseline with access trace',flush=True)
    before=gate.cold(base,audit,'mapped-baseline')
    document=mapping(base,graph,[base/gate.KEYS])
    print('B: testing required hidden release',flush=True)
    negative=mapped_test(base,audit,job,document,probe,True)
    print('B: authorized read map excluding complete temporary projection',flush=True)
    positive=mapped_test(base,audit,job,document,probe,False)
    require(before['result']==positive['result'],'candidate-absent result differs')
    require(gate.dependencies(base,census)==graph,'changed retained graph')
    path=audit/('mapped-graph-'+job+'.json')
    gate.sealed(path,graph)
    proof=dict(graph=seal(graph),graph_file=path.name,paths=len(graph),tested_missing=seal(sorted(names)),
               before=before,negative=negative,positive=positive,verifier=gate.sha(Path(__file__)))
    checks={k:guard.receipt('B',p,'retained input map; mandatory release negative; independent syscall trace',
                            proof) for k,p in a['plans'].items()}
    gate.sealed(audit/'B.json',dict(checks=checks,evidence=proof))
    print('B_OK',len(graph),before['result'],positive['method'],positive['read_count'],flush=True)


def main(args):
    os.umask(0o077)
    job=os.environ.get('SLURM_JOB_ID','')
    require(job.isdigit() and sys.platform=='linux','NERSC compute allocation required')
    base=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    w=base/'v2.23'
    audit=w/'private_storage'
    require(w.resolve()==w and (w/'run').resolve()==Path.cwd() and audit.resolve()==audit
            and audit.stat().st_uid==os.getuid() and not audit.stat().st_mode&0o077,
            'unverified runtime')
    if len(args)==5 and args[0]=='witness':
        _,name,path,stamp,probe=args
        require(name in ('hide-required','retained') and Path(path).parent==audit,'invalid evidence entry')
        launch(base,Path(path),stamp,Path(probe),name=='hide-required')
        return
    require(args==['B'],'B only; no cleanup operations in this module')
    lock=os.open(audit/'gate.lock',os.O_RDWR|os.O_CREAT|os.O_NOFOLLOW,0o600)
    try:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        replay(base,audit,job)
    finally:
        os.close(lock)


if __name__=='__main__':
    main(sys.argv[1:])
