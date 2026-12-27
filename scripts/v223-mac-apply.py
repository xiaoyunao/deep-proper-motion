"""Mac aggregate cleanup controller. No discovery and no default deletion.

The first operation ('seal') requires separately retrieved server cold and B
receipts. Dry and apply are separate invocations. Each batch requires an
independent fresh activity handoff; a later server cold handoff must validate
the previous batch first. Never invoke through ordinary science scripts.
"""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import runpy
import stat
import subprocess
import sys
import time

mod = runpy.run_path(str(Path(__file__).with_name('v223-mac.py')),run_name='local_evidence')
guard = mod['guard']
require = guard.require
log = mod['LOG']
audit = mod['AUDIT']
digest = mod['evidence']
stamp = mod['stamp']
root = mod['ROOT']
code = sha256(Path(__file__).read_bytes()).hexdigest()
hex64 = re.compile(r'[a-f0-9]{64}')
parts = {'pilot':(0,), 'remaining':(1,2,3)}
baseline_reader='841d8f1846a6ab649f5f04e44442c71ebbd9498ac04ac080ca98352101344cb2'
first='86f5fd1cb585fa8a1c416721ea9e965b8349421b038c9b84b0041628224ee911'
second='523df6eadaaf93475e58bc5053f1f405b89cd0b3f8ef482caae5b03541ef7fed'


def safe(p):
    s=p.lstat()
    require(p.resolve()==p and stat.S_ISREG(s.st_mode) and s.st_nlink==1 and
            s.st_uid==os.getuid() and not s.st_mode&0o022,'unsafe evidence path')
    return p


def receipt(p):
    return json.loads(safe(p).read_bytes())


def write(name, payload):
    stamp(log/(name+'.json'),dict(body=payload,sha=guard.seal(payload),code=code,guard=guard.GUARD))


def read(name):
    entry=receipt(log/(name+'.json'))
    require(entry['sha']==guard.seal(entry['body']) and entry['code']==code
            and entry['guard']==guard.GUARD,'receipt or code changed')
    return entry['body']


def local():
    a=log/'history-A.json'
    b=log/'retained-B/result.json'
    require(mod['SIGN']==baseline_reader and digest(safe(a))==first and digest(safe(b))==second,'A/B changed')
    checked=mod['metadata']()
    retained=receipt(b)
    require(retained['plan']==first and retained['guard']==guard.GUARD and
            retained['groups']==[x['batch'] for x in checked['plans']] and
            retained['success']['denied']==retained['hidden']['denied']==172 and
            retained['hidden']['hidden_error']=='PermissionError' and
            len(retained['success']['tables'])==6,'local B mismatch')
    require(mod['git']('branch','--show-current').decode().strip()==checked['branch'],
            'worktree changed branches')
    for previous in {retained['retained']['working'],
                     *(a['receipt']['proof']['head'] for a in checked['plans'])}:
        mod['git']('merge-base','--is-ancestor',previous,'HEAD')
    for name,signature in retained['success']['tables'].items():
        require(digest(root/name)==signature,'published table changed')
    return checked,retained


def verify_replay(proof):
    # The alternative requires both a denied Python read and independent native
    # traces. The digest binds the exact verifier that checks all REQUIRED reads,
    # resolves the successful native opens, and rejects any masked dependency.
    before,neg,pos=(proof[k] for k in ('before','negative','positive'))
    require(before['method']=='plain' and neg['rc']!=0 and neg['result'] is None
            and before['rc']==pos['rc']==0 and before['result']==pos['result']
            and hex64.fullmatch(pos['result']) and neg['method']==pos['method'],
            'server exclusion test failed')
    for k in (before,neg,pos):
        for name in ('sha','read_signature'):
            require(hex64.fullmatch(k[name]),'missing execution checksum')
    if pos['method'] in ('landlock','bwrap'):
        return
    require(pos['method']=='retained-map+strace' and
            proof['verifier']==digest(root/'src/deep_pm/accept_replay_v223.py'),
            'unknown replay or verifier changed')
    require(neg['manifest']==pos['manifest'] and hex64.fullmatch(pos['manifest']),
            'inconsistent read maps')
    traces=(before,neg,pos)
    for r in traces:
        require(hex64.fullmatch(r['access']) and r['read_count']>0 and
                r['read_signature']!=guard.seal({}),'empty trace')
    require(pos['read_count']>=7 and neg['read_count']<pos['read_count'] and
            neg['read_signature']!=pos['read_signature'] and
            len({x['access'] for x in traces})==3 and len({x['sha'] for x in traces})==3,
            'negative and positive native tracing could not be distinguished')


def full_b(server_sig):
    s=audit/'receipts/B-public.json'
    require(hex64.fullmatch(server_sig) and digest(safe(s))==server_sig,'remote B digest mismatch')
    envelope=receipt(s)
    proof=envelope['proof']
    require(envelope['guard']==guard.GUARD and envelope['code']==digest(root/'src/deep_pm/accept_storage_v223.py')
            and envelope['sha']==guard.seal(proof),'changed server evidence')
    for key in ('graph','tested_missing'):
        require(hex64.fullmatch(proof[key]),'no graph signature')
    require(proof['paths']>0,'empty dependency graph')
    verify_replay(proof)
    p=audit/'receipts/cold.json'
    cold=receipt(p)
    require(proof['before']['result']==proof['positive']['result']==digest(p),'cold signature mismatch')
    idx=receipt(audit/'receipts/index.json')['parts']
    require(len(idx)==33 and len(cold['counts'])==8 and cold['counts'][7]==0 and
            cold['counts'][:5]==[902921192,518647598,258785,270734256,262680024] and
            cold['counts'][6]==sum(t['n'][7] for t in idx) and cold['counts'][5]>=cold['counts'][6],
            'wrong catalogue')
    ex=cold['examples']
    require(ex['components']==[0,1,2,3] and 0<ex['pm']<ex['rows'] and
            min(ex[k] for k in ('revised','edges','two','selection','multi','distinct_members'))>0
            and hex64.fullmatch(ex['ordered']) and all(cold[k] for k in ('wrap','cluster','qso','motion')),
            'incomplete cold coverage')
    test=safe(audit/'unit.log')
    ok=re.search(r'(\d+) passed',test.read_text())
    require(ok and int(ok.group(1))>=18 and not re.search('failed|error',test.read_text(),re.I),
            'guard tests missing')
    return dict(remote_b=server_sig,compact=proof,cold=digest(p),tests=digest(test),
                examples=guard.seal(ex),implementation=code,local_A=first,local_B=second)


def whitelist(plans,k):
    return guard.seal([plans[i]['batch'] for i in parts[k]])


def seal_b(sha):
    meta,ret=local()
    proof=full_b(sha)
    checks=[guard.receipt('B',x['manifest'],'Restricted cold replay, independent access denial and exact J catalogue checks',
                          proof) for x in meta['plans']]
    tokens={k:whitelist(meta['plans'],k) for k in parts}
    with (log/'guard-check.log').open('xb') as fp:
        fp.write(safe(audit/'unit.log').read_bytes())
        fp.flush()
        os.fsync(fp.fileno())
    require(digest(log/'guard-check.log')==proof['tests'],'test log changed during seal')
    write('B-joined',dict(proof=proof,checks=checks,tokens=tokens))
    print('Batch fingerprints',tokens)


def handoff(role,signature,server):
    # Fresh, separately sourced observation from the NERSC operator. No arbitrary paths,
    # no private Slurm output, and no ability to claim a stale check was recent.
    require(hex64.fullmatch(signature),'invalid status handle')
    p=log/('handoff-'+role+'-'+signature+'.json')
    x=receipt(p)
    require(digest(p)==signature and x['builder']==digest(Path(__file__).resolve().with_name('v223-mac-status.py')) and
            x['queue_hash']==sha256(b'').hexdigest() and x['parents']>0 and
            all(hex64.fullmatch(x[k]) for k in ('parent','cold','accounting','job_register','log_hash')) and
            x['role']==role and x['cold']==server['cold'] and x['terminal'] is True and
            x['relevant_active']==0 and x['relevant_pending']==0 and x['retry']==0
            and hex64.fullmatch(x['status_sha']) and 0<=time.time_ns()-x['observed_ns']<300*10**9,
            'live terminal receipt required')
    return x


def activity(paths):
    # C never reads process arguments or credentials. Verify descriptor visibility
    # against an owned, open positive control before interpreting no matches.
    def files(query):
        return subprocess.run(['/usr/sbin/lsof','-nP','-Fpfn',*map(str,query)],
                              capture_output=True,timeout=45)
    marker=log/'history-A.json'
    with marker.open('rb'):
        test=files([marker])
        require(test.returncode==0 and ('p'+str(os.getpid())).encode() in test.stdout
                and not test.stderr,'descriptor query unavailable')
    current=files(paths)
    require(current.returncode==1 and not current.stdout and not current.stderr,
            'active handles or inconclusive lsof')
    users=subprocess.check_output(['/bin/ps','-A','-o','pid=,uid=,comm=']).decode().splitlines()
    require(len(users)>1,'process visibility unavailable')
    mounts=subprocess.check_output(['/sbin/mount']).decode().splitlines()
    require(not any(str(p) in m for m in mounts for p in paths),'new mount')
    return dict(open=0,control=True,processes=len(users),uid_count=len({r.split()[1] for r in users if r.split()}),
                mounts=guard.seal(mounts),asof=time.time_ns())


def unlinked(items):
    # Check this manifest only. No file names or process data are logged.
    check=subprocess.run(['/usr/sbin/lsof','-nP','+L1','-FDi'],capture_output=True,timeout=45)
    require(check.returncode in (0,1) and not check.stderr and
            (check.returncode==0 or not check.stdout),'open-unlinked check unavailable')
    keys={(q['dev'],q['ino']) for q in items}
    dev=None
    hits=0
    for line in check.stdout.splitlines():
        if line.startswith((b'p',b'f')):dev=None
        elif line.startswith(b'D'):dev=int(line[1:],0)
        elif line.startswith(b'i') and dev is not None:
            hits+=int((dev,int(line[1:])) in keys)
    require(hits==0,'manifest inode remains held open')
    return dict(open_unlinked=hits,checked=len(items),at=time.time_ns())


def queue(k):
    meta,_=local()
    b=read('B-joined')
    now=full_b(b['proof']['remote_b'])
    # A newer unit run is allowed, but the original result is archived and
    # protected. Code and all scientific evidence must still agree exactly.
    require(now|{'tests':b['proof']['tests']}==b['proof'] and
            digest(safe(log/'guard-check.log'))==b['proof']['tests'],'remote evidence drifted')
    if k=='remaining':
        pilot=read('verified-pilot')
        require(pilot['server']['cold']==b['proof']['cold'] and
                pilot['local']==read('after-pilot')['evidence'],'pilot signoff missing')
    groups=[(i,meta['plans'][i],b['checks'][i]) for i in parts[k]]
    return meta,b,groups


def validate_export(p,item,old):
    base=Path(p['root'])
    if base==mod['TMP']:
        fresh=mod['binding_check'](item)
    else:
        reference=receipt(root/'results/summary/v223_history_sources.json')['aggregates']
        fresh=mod['export_check'](base,item,reference)
    require(fresh==old,'content, private size or provenance changed')


def run_batch(k,token,live,execute):
    metadata,b,groups=queue(k)
    require(hex64.fullmatch(token) and token==whitelist(metadata['plans'],k)==b['tokens'][k],
            'incorrect batch fingerprint')
    trial=read('dry-'+k) if execute else None
    if execute:require(trial['token']==token,'wrong dry run')
    before=mod['state']()
    group_ids=[a['manifest'] for _,a,_ in groups]
    items=[q for m in group_ids for q in m['items']]
    protected,graph=mod['retained_set'](items)
    require(graph['adopted']==receipt(log/'retained-B/result.json')['retained']['adopted'],
            'retained aggregates changed')
    attrs=('dev','ino','mode','uid')
    for path,xx in metadata['before']['paths'].items():
        require(all(before['paths'][path][attr]==xx[attr] for attr in attrs),'root identity changed')
    paths=[Path(m['root'])/q['rel'] for m in group_ids for q in m['items']]
    for _,a,_ in groups:
        p=a['manifest']
        require(guard.plan(p['root'],[q['rel'] for q in p['items']])==p,'whitelist changed')
        for q,old in zip(p['items'],a['receipt']['proof']['objects'],strict=True):validate_export(p,q,old)
    monitor=activity(paths)
    status=handoff(k,live,b['proof'])
    if k=='remaining':
        require(status['observed_ns']>=read('verified-pilot')['server']['observed_ns'],'stale continuation')
    batch=[]
    for i,a,check_b in groups:
        p=a['manifest']
        current=guard.receipt('C',p,'Reopened objects, independent live status, no handles, validated objects and protected set',
                              dict(scheduler=status,monitor=monitor,program=code,machine=before,
                                   retained=guard.seal(graph),batch=token,part=i))
        checks=[a['receipt'],check_b,current]
        opts=dict(active=False,protected=protected,journal=log/f'removal-{i}.jsonl')
        dry=guard.run(p['root'],p,checks,**opts)
        require(dry['logical']==a['logical'] and dry['allocated']==a['allocated']
                and dry['count']==len(p['items']),'dry controls mismatch')
        if execute:require(trial['groups'][str(i)]['batch']==dry['batch'],'dry membership changed')
        batch.append((i,p,checks,opts,dry))
    record=dict(token=token,groups={str(i):dry for i,_,_,_,dry in batch},
                checks={str(i):c for i,_,c,_,_ in batch},graph=graph)
    write(('C-' if execute else 'dry-')+k,record)
    if not execute:
        print('Dry check only',k,token,len(paths),sum(q['size'] for q in items))
        return
    actual=[]
    for i,p,checks,opts,dry in batch:
        handoff(k,live,b['proof'])
        # The release and guard are immutable. A documentation/receipt edit or
        # commit is permitted only after checking a fresh reverse graph.
        local()
        require(full_b(b['proof']['remote_b'])|{'tests':b['proof']['tests']}==b['proof'],
                'changed server or controller')
        subset=[item for rest,plan,_ in groups if rest>=i for item in plan['manifest']['items']]
        fresh,latest=mod['retained_set'](subset)
        require(latest['adopted']==graph['adopted'] and not latest['aliases'],
                'protected set changed during batch')
        opts['protected']=fresh
        active=activity([Path(p['root'])/q['rel'] for q in p['items']])
        require(time.time_ns()-active['asof']<15*10**9 and
                git_head()==latest['working'],'head changed during final reverse check')
        write('checked-'+str(i),dict(initial_head=graph['working'],active=active,
                                     rechecked=latest,token=token,part=i))
        result=guard.run(p['root'],p,checks,execute=True,dry=dry,**opts)
        lines=[json.loads(s) for s in safe(opts['journal']).read_text().splitlines()]
        require(lines[-1]['state']=='complete' and lines[-1]['batch']==result['batch'] and
                sum(x['state']=='removed' for x in lines)==result['count'],'partial removal. Stop.')
        actual.append(dict(receipt=result,journal=digest(opts['journal'])))
    require(not any(os.path.lexists(p) for p in paths),'unexpected surviving object')
    totals=dict(files=len(items),logical=sum(x['size'] for x in items),
                allocated=sum(512*x['blocks'] for x in items),
                private_before=sum(x['private_bytes'] for _,a,_ in groups for x in a['receipt']['proof']['objects']))
    write('completed-'+k,dict(actual=actual,when=time.time_ns(),before=before,immediate=mod['state'](),
                              totals=totals,handles=unlinked(items)))
    print('Completed local action. Separate post-check required',k)


def git_head():
    return mod['git']('rev-parse','HEAD').decode().strip()


def post(k):
    completed=read('completed-'+k)
    expected=receipt(log/'retained-B/result.json')['success']
    positive=mod['replay']('post-read-'+k)
    require(positive['tables']==expected['tables'] and positive['readback']==expected['readback'],
            'post replay mismatch. Stop and recover from retained Git objects')
    write('after-'+k,dict(evidence=guard.seal(completed),cold=positive,after=mod['state']()))
    print('Local post replay complete',k)


def close(k,live):
    completed=read('completed-'+k)
    positive=read('after-'+k)
    require(positive['evidence']==guard.seal(completed),'post signature mismatch')
    m,b,groups=queue(k)
    status=handoff('post-'+k,live,b['proof'])
    require(status['observed_ns']>positive['after']['time'] and status['log_mtime']>completed['when']//10**9,
            'need an independent post-action cold read')
    items=[x for _,a,_ in groups for x in a['manifest']['items']]
    require(all(not os.path.lexists(Path(a['manifest']['root'])/x['rel'])
                for _,a,_ in groups for x in a['manifest']['items']),'deleted path rematerialized')
    write('verified-'+k,dict(local=positive['evidence'],server=status,delayed=mod['state'](),
                             handles=unlinked(items)))
    print('Local and remote post checks agreed',k)


def main():
    mod['setup']()
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('operation',choices=['seal','dry','apply','post','close'])
    parser.add_argument('batch',choices=list(parts),nargs='?')
    parser.add_argument('--sha')
    parser.add_argument('--token')
    args=parser.parse_args()
    if args.operation=='seal':
        require(args.batch is None and args.sha and args.token is None,'seal needs remote SHA only')
        seal_b(args.sha)
    elif args.operation in ('dry','apply'):
        require(args.batch and args.sha and args.token,'live SHA and fingerprint required')
        run_batch(args.batch,args.token,args.sha,args.operation=='apply')
    elif args.operation=='post':
        require(args.batch and not args.sha and not args.token,'separate post replay only')
        post(args.batch)
    else:
        require(args.batch and args.sha and not args.token,'post handoff required')
        close(args.batch,args.sha)


if __name__=='__main__':
    main()
