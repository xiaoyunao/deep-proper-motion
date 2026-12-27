"""Forensic verification for one retired v2.5 in-memory DuckDB spill.

This is neither a temporary-file finder nor a general-purpose cleanup tool.
Its evidence is tied to the historical producer, terminal queue record,
incident log and byte-identical completion receipts. Never touches the parent
directory, any cache, any other spill, any code, or any scientific bytes.
"""
import fcntl
import gzip
import json
import os
from pathlib import Path
import re
import sys

from . import accept_guard_v223 as guard
from . import accept_storage_v223 as gate
from . import accept_replay_v223 as replay
from .accept_guard_v223 import require,seal

SELF=Path(__file__)
STAMP=gate.sha(SELF)
CHECKOUT='v2.5/release-be23f46'
TMP=CHECKOUT+'/.tmp'
REL=TMP+'/duckdb_temp_storage-0.tmp'
GEN='e2345fb1337fbc9af50e831ccfeee9574db37fa73d225ceaa6c4d5149f409d29'
WORKER='267a30dd8ef0252725b0cc52edef2c619e3b0cf26d1ecedb992045752b50b7ef'
PLAN='4f97612592cc5a7a74cb545fc78c8ac06fc54c6ab718180af623fabdbbaa75af'
CLOSURE='b5c98e34788574073ceb16795f91eb9149e7b04925b3fd3b274f7b0f6afd2b9f'
COMPLETION={
    '0-4528':'156f15dba636ec217b9ff2da701ec58e22d4a2530c54f9b9f16f717cee481b5d',
    '4528-9056':'7c453708b14b23999cf5a8df537669473ba6e969917a7e5a113f5778958db9fe',
    '9056-13584':'80cca469e30cf43efac340f1c24f19d7d6e7a40fe826a15ba3b4a7ada96ffa1f',
    '13584-18110':'90d76785c1a5ba01c842114755386b438ec796498f06c0bc903f4a49f0121ecd'}
FINISH='2c1aca31f5fff6599b2b55f626a5733a8178dd1af36b428addb16c80e9032858'


def save(audit,name,content):
    gate.sealed(audit/('spill-'+name+'.json'),dict(checker=STAMP,body=content))


def read(audit,name):
    z=gate.record(audit/('spill-'+name+'.json'))
    require(z['checker']==STAMP==gate.sha(SELF),'forensic verifier changed')
    return z['body']


def private_jobs(b):
    f=gate.protected_file(b/'v2.23/private_oldjobs.json')
    roles=gate.read(f)
    require(set(roles)=={'writer','precursor','replacements'} and isinstance(roles['replacements'],list),
            'incomplete old job roles')
    ids=[roles['writer'],roles['precursor'],*roles['replacements']]
    require(len(ids)==len(set(ids))==7 and all(re.fullmatch('[0-9]+',i) for i in ids),
            'invalid historical allocations')
    return roles


def completion(b):
    paths={}
    def keep(f,digest):
        require(f.resolve()==f and f.is_file() and f.stat().st_uid==os.getuid() and
                gate.sha(f)==digest,'changed historical evidence '+f.name)
        paths[str(f)]=[str(f),digest,gate.describe(f)]
    keep(b/CHECKOUT/'src/deep_pm/member_links_v25.py',GEN)
    keep(b/CHECKOUT/'scripts/v25-worker.sh',WORKER)
    keep(b/'v2.4/joint/registration/private_full_coordinate_plan.json',PLAN)
    keep(b/'v2.4/joint/catalogue/v22_catalogue_ownership_summary.json',CLOSURE)
    d=b/'v2.5/public'
    cores=claims=links=0
    jobs=[]
    for interval,sig in COMPLETION.items():
        lo,hi=[int(x) for x in interval.split('-')]
        p=d/f'v25_member_links_{interval}_summary.json'
        keep(p,sig)
        z=gate.read(p)
        jobs.append(z['slurm_job'])
        require(z['registration_sha256']==PLAN and
                z['closure_sha256']==CLOSURE and z['cores']==hi-lo and
                z['all_claimed_measurements']==z['linked_measurements'],'incomplete replacement')
        cores+=hi-lo
        claims+=z['linked_measurements']
        links+=z['evidence_rows']
    require((cores,claims,links)==(18110,1661268943,273868506),'replacement counts')
    final=d/'v25_alias_link_closure_summary.json'
    keep(final,FINISH)
    r=gate.read(final)
    require(sorted([*jobs,r['slurm_job']])==sorted(private_jobs(b)['replacements']),
            'replacements do not match signed summaries')
    require(r['registered_cores']==cores
            and r['secure_one_to_one_nsc_baseline']==84590046,'final member readout')
    return paths


def target(b):
    d=b/TMP
    require(d.resolve()==d and d.stat().st_uid==os.getuid() and
            list(d.iterdir())==[b/REL],'unexpected temporary contents')
    f=b/REL
    s=f.lstat()
    require(f.resolve()==f and f.is_file() and s.st_uid==os.getuid() and s.st_nlink==1
            and s.st_blocks*512==224661504 and s.st_size==224657408
            and s.st_mtime_ns//10**9==s.st_ctime_ns//10**9,
            'different object from prior inventory')
    require(b.parent.stat().st_uid==os.getuid() and not b.parent.stat().st_mode&0o077,
            'PScratch has lost its exclusive parent')
    with f.open('rb') as fp:
        p=fp.read(128)
    require(len(p)==128 and p[:4] not in (b'PAR1',b'PK\x03\x04',b'SQLi',b'SIMP')
            and p[8:12]!=b'DUCK','possible persistent database or recovery file')
    return s.st_mtime_ns//10**9


def clear_alias(path,b):
    p=Path(path)
    require(p!=b/REL and p not in (b/REL).parents,'alias covers retired spill')


def dependencies(b,census):
    graph=gate.dependencies(b,census)
    for path,row in completion(b).items():
        if path in graph:
            target,sig,meta=graph[path]
            require(target==row[0] and sig in (None,row[1]) and meta==row[2],
                    'different retained signatures')
        graph[path]=row
    for loc in ('home','scratch'):
        old=Path(census[loc]['root'])
        for t in census[loc]['parts']:
            for rel,alias in t['aliases']:
                clear_alias(alias,b)
                p=old/rel
                if p.is_symlink():
                    clear_alias(p.resolve(),b)
    for path in (b,b/'v2.5',b/CHECKOUT,b/'v2.23',Path.home()/'projects/deep-proper-motion'):
        for p in path.iterdir():
            if p.is_symlink():clear_alias(p.resolve(),b)
    for path,(actual,_,stat) in graph.items():
        clear_alias(path,b)
        clear_alias(actual,b)
        p=Path(path)
        if p.suffix in ('.json','.py') and (stat[3]<100*2**20 or p.name in ('private_dependencies.json','release.json')):
            contents=p.read_text()
            require(TMP not in contents and Path(REL).name not in contents,'possible active reference')
    return graph

def verify_plan(b,plan):
    require(plan['root']==str(b) and plan['guard']==guard.GUARD and len(plan['items'])==1 and
            plan['items'][0]['rel']==REL and plan['items'][0]['kind']=='file','unexpected object')
    require(guard.plan(b,[REL])==plan,'historical spill identity changed')


def phase_a(b,d,job,survey):
    require(survey.isdigit() and not (d/'spill-A.json').exists(),'check the prior survey')
    census=gate.record(d/('census-'+survey+'.json'))
    require(census['scratch']['root']==str(b) and not any(CHECKOUT in str(x)
            for x in census['scratch']['retained_errors']),'census coverage unknown')
    parts=[p for p in census['scratch']['parts'] for r in p['large']
           if r==[REL,224657408,224661504]]
    require(len(parts)==1,'not one inventory item')
    piece=b/'v2.23/private_inventory_scratch'/parts[0]['path']
    require(gate.sha(piece)==parts[0]['sha'],'changed path inventory')
    with gzip.open(piece,'rb') as stream:
        hits=[json.loads(line) for line in stream if REL.encode() in line]
    s=(b/REL).lstat()
    require(len(hits)==1 and hits[0][:12]==[REL,s.st_mode,s.st_uid,s.st_dev,s.st_ino,1,
            s.st_size,s.st_blocks*512,s.st_mtime_ns,s.st_ctime_ns,None,None],
            'historical candidate changed or extra alias')
    writer=terminal(b,job,target(b))
    proof=dict(producer=writer,retained=completion(b),inventory=seal(census),survey=survey,
               snapshot=hits[0],piece=parts[0]['sha'],
               original='be23f4613b05a79372f51d4d0ca2e3f0512221ec',
               incident='99d814223043dbb26af0d4988bb3c2ae5bbf4473',
               replacements='c15faeaa9bc077afbc77d4b0bbb31254088850c8',
               outcome='1171b9666b015b872d4e74bff92db23211e040fe',
               kind='anonymous in-memory DuckDB spill in a failed parallel reduction',
               retained_effect='18110 signed member cores, 1661268943/1661268943 claims linked, 84590046 unique NSC')
    p=guard.plan(b,[REL])
    check=guard.receipt('A',p,'historical producer, failure, terminal accounting and complete replacement',proof)
    save(d,'A',dict(job=job,plan=p,check=check,evidence=proof))
    print('SPILL_A_OK',seal(p),flush=True)


def initial(b,d,job):
    a=read(d,'A')
    proof=a['evidence']
    require(job!=a['job'] and proof['retained']==completion(b) and
            proof['producer']==terminal(b,job,target(b)),'replaced receipt or job state changed')
    census=gate.record(d/('census-'+proof['survey']+'.json'))
    require(proof['inventory']==seal(census),'inventory changed')
    p=a['plan']
    verify_plan(b,p)
    graph=dependencies(b,census)
    item=p['items'][0]
    protected={tuple(row[2][:2]) for row in graph.values()}
    require((item['dev'],item['ino']) not in protected,'protected identity')
    return a,census,graph,protected


def phase_b(b,d,job):
    require(not (d/'spill-B.json').exists(),'already independent-check reviewed')
    a,census,graph,_=initial(b,d,job)
    before=gate.cold(b,d,'spill-baseline')
    doc=replay.mapping(b,graph,[b/TMP])
    negative=replay.mapped_test(b,d,job,doc,b/REL,True)
    positive=replay.mapped_test(b,d,job,doc,b/REL,False)
    require(positive['result']==before['result'] and graph==dependencies(b,census),'replay mismatch')
    save(d,'graph-'+job,graph)
    proof=dict(graph=seal(graph),before=before,positive=positive,negative=negative,
               checker=STAMP,disabled=TMP)
    check=guard.receipt('B',a['plan'],'cold baseline, retired checkout temporary subtree absent, release negative',
                        proof)
    save(d,'B',dict(job=job,proof=proof,check=check))
    print('SPILL_B_OK',before['result'],flush=True)


def usage(b,p,job):
    active=gate.usage(b,p)
    for proc in Path('/proc').iterdir():
        if not proc.name.isdigit():
            continue
        try:
            if proc.stat().st_uid!=os.getuid():
                continue
            cwd=(proc/'cwd').resolve()
            require(cwd!=b/CHECKOUT and b/CHECKOUT not in cwd.parents,'producer checkout in use')
            require('release-be23f46' not in (proc/'cmdline').read_text(errors='replace')
                    and TMP not in (proc/'maps').read_text(errors='replace'),'producer in use')
        except (FileNotFoundError,ProcessLookupError):
            continue
    require(CHECKOUT not in Path('/proc/self/mountinfo').read_text(),'checkout mount present')
    return dict(scheduler=gate.scheduler(b/'v2.23',job),usage=active,filesystem=gate.snapshots(b))


def rehearse(b,d,job,token=None):
    a,census,graph,protected=initial(b,d,job)
    B=read(d,'B')
    p=a['plan']
    require(job!=B['job'] and graph==read(d,'graph-'+B['job']) and
            seal(graph)==B['proof']['graph'],'B outdated')
    proof=dict(active=usage(b,p,job),retained=seal(graph),checker=STAMP,
               producer=a['evidence']['producer'])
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
    now=usage(b,p,job)
    save(d,'C-'+job,dict(job=job,checks=checks,dry=dry,active=now))
    action=guard.run(b,p,checks,execute=True,dry=dry,**options)
    rows=[json.loads(r) for r in path.read_text().splitlines()]
    require([r['state'] for r in rows]==['begin','intent','removed','complete'] and
            rows[-1]['batch']==token and gate.counts(action)==gate.counts(dry) and not action['dry_run'],
            'incomplete ledger')
    print('SPILL_ACTION',gate.counts(action),flush=True)
    after=gate.cold(b,d,'spill-post')
    require(after['result']==B['proof']['before']['result'] and graph==dependencies(b,census)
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
        if len(args)==2 and args[0]=='A':
            phase_a(b,d,job,args[1])
        elif args==['B']:
            phase_b(b,d,job)
        elif args==['dry']:
            rehearse(b,d,job)
        elif len(args)==2 and args[0]=='C' and re.fullmatch('[0-9a-f]{64}',args[1]):
            rehearse(b,d,job,args[1])
        else:
            raise guard.Refused('expected A SURVEY_ID | B | dry | C RECEIPT_SHA')
    finally:
        os.close(lock)

def provenance(text,mtime,roles):
    """Require the known incident AND the distinct writer, using actual intervals."""
    replacement=set(roles['replacements'])
    incidents={roles['precursor'],roles['writer']}
    records={}
    writers=[]
    for line in text.splitlines():
        elements=line.split('|',6)
        require(len(elements)==7,'malformed old allocation record')
        key,name,status,restart,start,end,submit=elements
        if key not in incidents|replacement and CHECKOUT not in submit:
            continue
        require(key not in records and not int(restart or 0),'repeated historical allocation')
        state=status.split()[0]
        require(state in ('COMPLETED','FAILED','CANCELLED','TIMEOUT','OUT_OF_MEMORY','NODE_FAIL'),
                'unresolved historical job')
        if key in replacement:
            require(state=='COMPLETED' and int(start)>mtime and int(end)>=int(start),'replacement incomplete')
        if key in incidents:
            require(name.startswith('dpm25-members') and state=='FAILED' and
                    CHECKOUT in submit and 'member_links_v25' in submit,
                    'unexpected generating command')
        if CHECKOUT in submit and start.isdigit() and end.isdigit() and int(start)<=mtime<=int(end):
            writers.append(key)
        records[key]=[name,status,restart,start,end,seal(submit)]
    require(incidents|replacement<=records.keys(),'missing historical incident or replacement jobs')
    require(writers==[roles['writer']] and records[roles['writer']][0]=='dpm25-members-r1','not one known writer')
    return records


def terminal(b,job,mtime):
    w=b/'v2.23'
    gate.terminal(w,job)
    roles=private_jobs(b)
    jobs=provenance(gate.protected_file(w/(job+'.oldacct')).read_text(),mtime,roles)
    root=b/'v2.5'
    ledger=root/'private_allocations.txt'
    known=set(ledger.read_text().split())
    require({roles['precursor'],roles['writer']}<=known,'incident missing from project ledger')
    proof={}
    for i in (roles['precursor'],roles['writer']):
        p=root/'logs'/(jobs[i][0]+'-'+i+'.log')
        require(p.resolve()==p and p.is_file() and p.stat().st_uid==os.getuid(),'incident log missing')
        text=p.read_text(errors='replace')
        require(('error' in text.lower() or 'exception' in text.lower()) and
                (i!=roles['precursor'] or 'duckdb_temp_storage' in text.lower()) and
                (i!=roles['writer'] or CHECKOUT+'/src/deep_pm/member_links_v25.py' in text),
                'unconfirmed historical failure')
        proof[i]=[gate.sha(p),gate.describe(p)]
    return dict(accounting=jobs,logs=proof,ledger=gate.sha(ledger),binding=gate.sha(w/'private_oldjobs.json'))


if __name__=='__main__':
    main(sys.argv[1:])
