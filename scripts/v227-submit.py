"""Submit one scoped, no-requeue allocation after checking live personal and project reserves."""
from pathlib import Path
import os, sys, json, subprocess, fcntl, math
def call(*args):
    return subprocess.check_output(args,text=True).strip()
def hours(t):
    d,_,s=t.rpartition('-')
    return int(d or 0)*24+sum(float(x)*60**(i-2) for i,x in enumerate(reversed(s.split(':'))))
def within(cap,spent,running,request,final=False,pilot=False):
    if any(not math.isfinite(a) or a<0 for a in [cap,spent,running,request]):return False
    if cap>1.20 or (pilot and request>.03):return False
    return spent+running+request<=cap*(1 if final else .85)
def main():
    os.umask(0o077)
    label="227"
    path=Path(os.environ['PSCRATCH'])/'deep-proper-motion/v2.27'
    if sys.argv[1]!='status':
        assert sys.argv[1] in ('interactive','debug','shared','regular')
        assert sys.argv[4] in 'count pilot split produce science groups validate audit'.split()
    anchor=Path(__file__).resolve().parents[1]
    lock=open(path/'private.lock','a')
    fcntl.flock(lock,fcntl.LOCK_EX)
    mode=sys.argv[1]
    size,files=call('du','-sk',str(path)).split()[0],len(call("find",str(path),"-type","f").splitlines())
    assert int(size)<43*1024**2 and files<4800
    stage=mode!='status'
    if stage:
        import time
        # salloc may return while its epilog still owns the name. Never
        # resubmit a live job. Only wait for a terminating parent to leave.
        expected='dpm'+label+'-'+sys.argv[4]
        for attempt in range(12):
            queued=[r.split('|') for r in call('squeue','-hu',os.environ['USER'],'-o','%j|%T').splitlines()]
            match=[q for n,q in queued if n.startswith("dpm227-")]
            if not match:break
            if set(match)!={'COMPLETING'}:raise RuntimeError('stage is active')
            time.sleep(5)
        else:raise RuntimeError('epilog still active')
    accounts=os.environ['DPM_ACCOUNT']
    pools=[accounts,accounts+'_g']
    ids=path/'private_jobs.txt'
    jobs=dict(l.split()[:2] for l in ids.read_text().splitlines()) if ids.exists() else {}
    balance={r['Project']:r for r in json.loads(call('iris','user','--json'))}
    log=[]
    for a,scale,limit in zip(pools,(256,128),(5.,1.)):
        q=balance[a]
        mine=q['Allocated(user)']-q['Charged(user)']
        project=q['Allocated']-q['Charged']
        probes={r.split()[0] for r in ids.read_text().splitlines() if r.split()[5] in ('pilot',)} if ids.exists() else set()
        running=spent=used_probe=0.
        initial=mine,project
        queued=set()
        seen=set()
        lines=call('squeue','-rh','-A',a,'-o','%i|%u|%l|%D|%q|%T|%C|%b').splitlines()
        for row in lines:
            i,user,t,n,*_=row.split('|')
            if i in queued: continue
            queued.add(i)
            bound=hours(t)*int(n)*(4 if "premium" in _[0] else 2 if _[0]=="high" else 1)
            project-=bound
            if user==os.environ['USER']:mine-=bound
            if i in jobs:running+=bound*(int(_[2])/256 if _[0] in ("shared","shared_interactive") else 1)
        afterq=mine,project
        history=call('sacct','-X','-nP','-a','-A',a,'-S','now-24hours','-o','jobid,user,elapsedraw,allocnodes,state,qos,alloctres,timelimitraw,restarts').splitlines()
        for row in history:
            i,user,sec,n,state,*_=row.split('|')
            if i not in queued and state not in ['RUNNING','PENDING','CONFIGURING','COMPLETING']:
                queued.add(i)
                project-=int(sec)*int(n or 0)/3600*(4 if "premium" in _[0] else 2 if _[0]=="high" else 1)
                if user==os.environ['USER']:mine-=int(sec)*int(n or 0)/3600*(4 if "premium" in _[0] else 2 if _[0]=="high" else 1)
        if jobs:
            for row in call('sacct','-X','-nP','-j',','.join(jobs),'-o','jobid,account,qos,elapsedraw,alloctres,state,timelimitraw,restarts').splitlines():
                i,account,qos,elapsed,tres,state,joblimit,restarts=row.split('|')
                if a!=account:continue
                seen.add(i)
                assert int(restarts or 0)==0
                if state.startswith(('COMPLETED','TIMEOUT','CANCELLED','FAILED','NODE_FAIL','OUT_OF_MEMORY','PREEMPTED')):
                    billing=dict(p.split('=',1) for p in tres.split(',') if '=' in p).get('billing')
                    assert billing or not int(elapsed)
                    if i in probes:used_probe+=int(elapsed)*int(billing or 0)/(3600*scale)
                    spent+=int(elapsed)*int(billing or 0)/(3600*scale)
                elif not any(line.startswith(i+"|") for line in lines):running+=float(joblimit)/60
                log.append(row)
        assert all(i in seen for i,p in jobs.items() if p==a)
        if a==pools[0]:
            limit=min(1.20,json.loads((path.parent/'v2.26/ledger.json').read_text())['regular_remaining']-2)
        else:limit=0
        cap=min(limit,.1*max(0,min(mine,project)))
        if a==pools[0]:
            frozen=path/'cap'
            if frozen.exists():cap=min(float(frozen.read_text()),cap)
            frozen.write_text(str(cap))
        print('raw',initial,'less queue',afterq)
        print(a,'reserve-adjusted',round(mine,3),round(project,2),'spent',round(spent,6),'open',running,'cap',cap)
        if stage and a==pools[int(mode=='gpu')]:
            minutes,cores=map(int,sys.argv[2:4])
            ratio={'gpu':.25,'interactive':cores/128,'shared':cores/128,'regular':1,'debug':1}[mode]
            assert 1<=cores<=128 and 1<=minutes<=60
            assert within(cap,spent,running,ratio*minutes/60,sys.argv[4] in ('validate','science','audit','groups'),sys.argv[4] in ('pilot',))
            assert mode in ('interactive','shared') and cores<=64
            if sys.argv[4] in ('pilot',): assert used_probe+ratio*minutes/60<=min(.03,.1*cap)
        with open(path/'private_audit.jsonl','a') as f:
            print(json.dumps([call('date','-Iseconds'),q,lines,history,log]),file=f)
    if not stage:return
    parents=call('sacct','-X','-nP','-S','2026-12-29T07:43:18','-o','jobid,jobname%40,state,elapsedraw')
    for row in parents.splitlines():
        i,n,st,sec=row.split('|')
        if n.startswith('dpm227-') and i not in jobs: raise RuntimeError('unreconciled parent '+i)
    assert not any(n.startswith('dpm227-') for n in call('squeue','-hu',os.environ['USER'],'-o','%j').splitlines())
    import re
    quota=call("showquota")
    print(quota)
    used,count=re.search(r"pscratch\s*\|\s*([.0-9]+)TiB.*?%\s*\|\s*([.0-9]+)M",quota).groups()
    assert float(used)<19.25 and float(count)<9.72
    assert all(re.fullmatch(r"[a-zA-Z0-9_.-]+",a) for a in sys.argv[4:])
    assert 'dpm'+label+'-'+sys.argv[4] not in call('squeue','-hu',os.environ['USER'],'-o','%j')
    gpu=mode=='gpu'
    a=pools[int(gpu)]
    assert mode=='interactive'
    import uuid
    with open(path/'intent.jsonl','a') as f:
        print(json.dumps([str(uuid.uuid4()),call('date','-Iseconds'),sys.argv,spent,running,ratio*minutes/60,size,files,cap]),file=f,flush=True)
        os.fsync(f.fileno())
    if mode=='shared':
        # Record the parent on submission even if it never starts.
        job=call('sbatch','--parsable','--no-requeue','-A',a,'-C','cpu','-q','shared',
            '-t',str(minutes),'-N1','-n1','-c',str(cores*2),'-J','dpm'+label+'-'+sys.argv[4],
            '-o',str(path/'%j.batch'),str(anchor/'scripts/v227-worker.sh'),str(anchor),*sys.argv[4:]).split(';')[0]
        assert job.isdigit()
        with ids.open('a') as fp: print(job,a,mode,minutes,cores,*sys.argv[4:],file=fp)
        print('accepted',job)
        return
    if mode=='interactive':
        assert cores<=64
        os.environ['DPM_INTERACTIVE']=str(minutes)+' '+str(cores)
        # Keep the lock during interactive allocations, including queue entry.
        subprocess.check_call(['salloc','-A',a,'-C','cpu','-q','shared_interactive','-t',str(minutes),'-N1','-n1','-c',str(cores*2),'-J','dpm'+label+'-'+sys.argv[4],str(anchor/'scripts/v227-worker.sh'),str(anchor),*sys.argv[4:]])
        return
if __name__=='__main__':main()
