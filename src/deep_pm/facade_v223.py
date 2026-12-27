"""Reverse check the known parent directory facades of the v2.5 terminal spill.
No alias may be a target. Registration A stays immutable in spillsafe_v223.
"""
import fcntl, os, re, json, sys
from pathlib import Path
from . import accept_storage_v223 as gate, accept_guard_v223 as guard
from .accept_guard_v223 import require,seal
from .spillsafe_v223 import (completion,clear_alias,verify_plan,usage,terminal,
                             target,CHECKOUT,TMP,REL,read,save)
from . import spillsafe_v223 as original
SELF=Path(__file__)
STAMP=gate.sha(SELF)

def facade(b,path,dest):
    require(path in {b/'v2.9'/kind/'v2.5' for kind in ('controls','adopted')}
            and path.parent.resolve()==path.parent and path.is_symlink()
            and path.lstat().st_uid==os.getuid() and os.readlink(path)==str(dest)
            and dest==b/'v2.5'==path.resolve(strict=True),'unregistered facade')
    alias=path/Path(REL).relative_to('v2.5')
    canonical=b/REL
    require(alias.resolve()==canonical and canonical.resolve()==canonical,'different underlying file')
    if os.path.lexists(canonical):
        require(not alias.is_symlink() and os.path.samefile(alias,canonical)
                and alias.stat().st_nlink==1,'alias does not resolve to unique target')
    else:require(not os.path.lexists(alias),'surviving alias file')
    return guard.identity(path.lstat())

def dependencies(b,census):
    graph=gate.dependencies(b,census)
    for path,row in completion(b).items():
        if path in graph:
            target,sig,meta=graph[path]
            require(target==row[0] and sig in (None,row[1]) and meta==row[2],
                    'different retained signatures')
        graph[path]=row
    via={}
    for loc in ('home','scratch'):
        old=Path(census[loc]['root'])
        for t in census[loc]['parts']:
            for rel,alias in t['aliases']:
                p=old/rel
                if Path(alias)==b/'v2.5':
                    via[str(p)]=facade(b,p,Path(alias))
                    continue
                clear_alias(alias,b)
                if p.is_symlink():
                    clear_alias(p.resolve(),b)
    require(len(via)==2,'facade roster changed')
    for p in (b/'v2.9').iterdir():
        if p.is_dir() and not p.is_symlink():
            q=p/'v2.5'
            if q.is_symlink():
                require(str(q) in via and via[str(q)]==facade(b,q,b/'v2.5'),'new facade')
    for handler in (SELF,original.SELF):
        graph[str(handler)]=[str(handler),gate.sha(handler),gate.describe(handler)]
    for path in (b,b/'v2.5',b/CHECKOUT,b/'v2.23',Path.home()/'projects/deep-proper-motion'):
        for p in path.iterdir():
            if p.is_symlink():clear_alias(p.resolve(),b)
    for path,(actual,_,stat) in graph.items():
        clear_alias(path,b)
        clear_alias(actual,b)
        p=Path(path)
        if p.suffix in ('.json','.py') and (stat[3]<100*2**20 or p.name in ('private_dependencies.json','release.json')):
            # The cohort's own forensic source records the literal path as evidence.
            if p in (SELF,original.SELF):continue
            contents=p.read_text()
            require(TMP not in contents and Path(REL).name not in contents,'possible active reference')
    return graph,via

def initial(b,d,job):
    a=read(d,'A')
    proof=a['evidence']
    require(job!=a['job'] and proof['retained']==completion(b) and
            proof['producer']==terminal(b,job,target(b)),'replaced receipt or job state changed')
    census=gate.record(d/('census-'+proof['survey']+'.json'))
    require(proof['inventory']==seal(census),'inventory changed')
    p=a['plan']
    verify_plan(b,p)
    graph,via=dependencies(b,census)
    item=p['items'][0]
    protected={tuple(row[2][:2]) for row in graph.values()}
    require((item['dev'],item['ino']) not in protected,'protected identity')
    return a,census,graph,protected,via


def rehearse(b,d,job,token=None):
    a,census,graph,protected,via=initial(b,d,job)
    B=read(d,'B')
    p=a['plan']
    require(job!=B['job'] and graph==read(d,'graph-'+B['job']) and
            seal(graph)==B['proof']['graph'] and B['proof']['facades']==via and B['proof']['checker']==STAMP,'B outdated')
    proof=dict(active=usage(b,p,job),retained=seal(graph),checker=STAMP,
               producer=a['evidence']['producer'],facades=via)
    checks=[a['check'],B['check'],guard.receipt('C',p,'current activity, identity and full closure',proof)]
    path=d/'spill.jsonl'
    options=dict(journal=path,active=False,protected=protected)
    dry=guard.run(b,p,checks,**options)
    if token is None:
        save(d,'dry',dict(job=job,checks=checks,dry=dry))
        print('SPILL_DRY',gate.counts(dry),flush=True)
        return
    old=read(d,'dry')
    require(old['job']!=job and token==seal(p)==old['dry']['batch'] and
            old['checks'][:2]==checks[:2] and gate.counts(dry)==gate.counts(old['dry']),'stale rehearsal')
    for name,row in via.items():
        require(facade(b,Path(name),b/'v2.5')==row,'alias changed before C')
    now=usage(b,p,job)
    save(d,'C-'+job,dict(job=job,checks=checks,dry=dry,active=now))
    action=guard.run(b,p,checks,execute=True,dry=dry,**options)
    rows=[json.loads(r) for r in path.read_text().splitlines()]
    require([r['state'] for r in rows]==['begin','intent','removed','complete'] and
            rows[-1]['batch']==token and gate.counts(action)==gate.counts(dry) and not action['dry_run'],
            'incomplete ledger')
    print('SPILL_ACTION',gate.counts(action),flush=True)
    after=gate.cold(b,d,'spill-post')
    require(after['result']==B['proof']['before']['result'] and (graph,via)==dependencies(b,census)
            and not os.path.lexists(b/REL),'stop, cold-read mismatch')
    save(d,'post',dict(batch=token,journal=gate.sha(path),actual=action,before=now,after=after,
                       fs=gate.snapshots(b)))
    print('SPILL_POST_OK',after['result'],flush=True)


def main(args):
    os.umask(0o077)
    job=os.environ.get('SLURM_JOB_ID','')
    require(__debug__ and job.isdigit() and sys.platform=='linux','NERSC allocation required')
    b=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    d=b/'v2.23/private_storage'
    require(d.resolve()==d and (b/'v2.23/run').resolve()==Path.cwd() and d.stat().st_uid==os.getuid()
            and not d.stat().st_mode&0o077,'unverified runtime')
    lock=os.open(d/'gate.lock',os.O_RDWR|os.O_CREAT|os.O_NOFOLLOW,0o600)
    try:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if args==['dry']:
            rehearse(b,d,job)
        elif len(args)==2 and args[0]=='C' and re.fullmatch('[0-9a-f]{64}',args[1]):
            rehearse(b,d,job,args[1])
        else:
            raise guard.Refused('expected dry | C RECEIPT_SHA')
    finally:
        os.close(lock)

if __name__=='__main__':main(sys.argv[1:])
