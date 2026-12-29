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
    if cap>51.20 or (pilot and request>.03):return False
    return spent+running+request<=cap*(1 if final else .85)
def main():
    os.umask(0o077)
    label="227"
    path=Path(os.environ['PSCRATCH'])/'deep-proper-motion/v2.27'
    if sys.argv[1]!='status':
        assert sys.argv[1] in ('interactive','debug','shared','regular')
        assert sys.argv[4] in 'count pilot split produce science groups validate audit wideindex wide seal widescore widegroups wideaudit nights'.split()
    anchor=Path(__file__).resolve().parents[1]
    lock=open(path/'private.lock','a')
    fcntl.flock(lock,fcntl.LOCK_EX)
    mode=sys.argv[1]
    size,files=call('du','-sk',str(path)).split()[0],len(call("find",str(path),"-type","f").splitlines())
    assert int(size)<1.54*1024**3 and files<97000
    if sys.argv[1]!='status':
        assert (anchor/'docs/extension_v227.md').is_file()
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
        # Additional 50 CPU hours, explicitly authorised after production pilot only.
        safe=max(0,min(mine,project))
        cap=min(limit,.1*safe)
        if a==pools[0]:
            assert limit>0
            cap=min(50.+cap,safe,51.20)
        if a==pools[0]:
            frozen=path/'wide.cap'
            if frozen.exists():cap=min(float(frozen.read_text()),cap)
            frozen.write_text(str(cap))
        print('raw',initial,'less queue',afterq)
        print(a,'reserve-adjusted',round(mine,3),round(project,2),'spent',round(spent,6),'open',running,'cap',cap)
        if stage and a==pools[int(mode=='gpu')]:
            minutes,cores=map(int,sys.argv[2:4])
            final=sys.argv[4] in ('nights','wideaudit','widegroups','widescore','seal','validate','science','groups','audit')
            total_nodes=(cores//128 if mode=='regular' else 1)
            # Wide reservation is incremental, with a second conservative stop in the worker.
            hi_gib,hi_files={'wideindex':(96,2400),'wide':(1380,78000),'wideaudit':(52,3600)}.get(sys.argv[4],(42,3000))
            if sys.argv[4]=='wide':
                import json as js
                rem=js.loads((path/'wide/roster.json').read_bytes())['remaining']
                active=[k for k in rem if not (path/'products'/k/'complete.json').exists()]
                high=sum((rem[k]['visits']*176+rem[k]['n']*1850) for k in active)
                hi_gib=min(hi_gib,math.ceil(high/2**30*1.17+max(6,2*total_nodes)))
                hi_files=min(hi_files,300*len(active)+100*total_nodes)
            assert int(size)/1024**2+hi_gib<=1.6*1024 and files+hi_files<=100000
            print('bound',hi_gib,hi_files)
            ratio={'gpu':.25,'interactive':cores/128,'shared':cores/128,'regular':total_nodes,'debug':1}[mode]
            assert 1<=minutes<=180
            if mode=='regular':
                assert cores%128==0 and 1<=total_nodes<=48
                assert total_nodes==1 or sys.argv[4]=='wide'
            else:assert 1<=cores<=64 and minutes<=60
            if sys.argv[4].startswith('wide') or sys.argv[4]=='seal':assert spent+running+ratio*minutes/60<=50.
            assert within(cap,spent,running,ratio*minutes/60,final,sys.argv[4] in ('pilot',))
            assert mode in ('interactive','regular')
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
    assert float(used)+hi_gib/1024+.01<19.50 and float(count)*1e6+hi_files+5000<9800000
    assert all(re.fullmatch(r"[a-zA-Z0-9_.-]+",a) for a in sys.argv[4:])
    assert 'dpm'+label+'-'+sys.argv[4] not in call('squeue','-hu',os.environ['USER'],'-o','%j')
    gpu=mode=='gpu'
    a=pools[int(gpu)]
    assert mode in ('regular','interactive')
    import uuid
    with open(path/'intent.jsonl','a') as f:
        print(json.dumps([str(uuid.uuid4()),call('date','-Iseconds'),sys.argv,spent,running,ratio*minutes/60,size,files,cap]),file=f,flush=True)
        os.fsync(f.fileno())
    if mode=='regular':
        assert spent+running+ratio*minutes/60<=50.
        job=call('sbatch','--parsable','--no-requeue','-A',a,'-C','cpu','-q','regular',
             '-t',str(minutes),'-N',str(total_nodes),'--exclusive','-J','dpm227-'+sys.argv[4],
             '-o',str(path/'%j.batch'),str(anchor/'scripts/v227-wide.sh'),str(anchor),str(minutes),*sys.argv[4:]).split(';')[0]
        assert job.isdigit()
        with ids.open('a') as fp:
            print(job,a,mode,minutes,cores,*sys.argv[4:],file=fp,flush=True)
            os.fsync(fp.fileno())
        print('accepted',job)
        return
    if mode=='interactive':
        assert cores<=64
        os.environ['DPM_INTERACTIVE']=str(minutes)+' '+str(cores)
        # Keep the lock during interactive allocations, including queue entry.
        subprocess.check_call(['salloc','-A',a,'-C','cpu','-q','shared_interactive','-t',str(minutes),'-N1','-n1','-c',str(cores*2),'-J','dpm'+label+'-'+sys.argv[4],str(anchor/'scripts/v227-worker.sh'),str(anchor),*sys.argv[4:]])
        return
if __name__=='__main__':main()
