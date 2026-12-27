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
    if cap>.80 or (pilot and request>.05):return False
    return spent+running+request<=cap*(1 if final else .85)
def main():
    os.umask(0o077)
    label="222"
    path=Path(os.environ['PSCRATCH'])/'deep-proper-motion/v2.22'
    if sys.argv[1]!='status':
        assert sys.argv[1] in ('interactive','debug','shared','regular')
        assert sys.argv[4] in ('pair','checks','stats','work','pilot','lock','eval','dev','final')
    anchor=Path(__file__).resolve().parents[1]
    lock=open(path/'private.lock','a')
    fcntl.flock(lock,fcntl.LOCK_EX)
    mode=sys.argv[1]
    stage=mode!='status'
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
        running=spent=0.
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
                    spent+=int(elapsed)*int(billing or 0)/(3600*scale)
                elif not any(line.startswith(i+"|") for line in lines):running+=float(joblimit)/60
                log.append(row)
        assert all(i in seen for i,p in jobs.items() if p==a)
        if a==pools[0]:
            last=json.loads((path.parent/'v2.15/ledger.json').read_text())
            prior=json.loads((path.parent/'v2.14/ledger.json').read_text())
            limit=min(.80,5-sum(json.loads((path.parent/f'v2.{i}/ledger.json').read_text())['cpu']['charged'] for i in [16,17,18,19,20,21])-last['cpu']['charged']-prior['cpu']['charged'],json.loads((path.parent/'v2.21/ledger.json').read_text())['regular_remaining']-2-.33)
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
            assert within(cap,spent,running,ratio*minutes/60,sys.argv[4]=='final' and 'open' in sys.argv,not jobs)
            assert mode=='interactive' and cores<=48
        with open(path/'private_audit.jsonl','a') as f:
            print(json.dumps([call('date','-Iseconds'),q,lines,history,log]),file=f)
    if not stage:return
    assert 'dpm'+label+'-'+sys.argv[4] not in call('squeue','-hu',os.environ['USER'],'-o','%j')
    gpu=mode=='gpu'
    a=pools[int(gpu)]
    if mode=='interactive':
        assert cores<=64
        os.environ['DPM_INTERACTIVE']=str(minutes)+' '+str(cores)
        # Keep the lock during interactive allocations, including queue entry.
        subprocess.check_call(['salloc','-A',a,'-C','cpu','-q','shared_interactive','-t',str(minutes),'-N1','-n1','-c',str(cores*2),'-J','dpm'+label+'-'+sys.argv[4],str(anchor/'scripts/v222-worker.sh'),str(anchor),*sys.argv[4:]])
        return
    command=['sbatch','--parsable','--no-requeue','-A',a,'-C','gpu' if gpu else 'cpu','-q','shared' if mode in ('gpu','shared') else mode,'-t',str(minutes),'-N1','-n1','-c',str(2*cores),'-J','dpm'+label+'-'+sys.argv[4],'-o',str(path/'%j.log')]
    if os.getenv('DPM_AFTER'):
        parent=os.environ['DPM_AFTER']
        assert parent.isdigit() and parent in jobs and jobs[parent]==a
        command+=['--dependency=afterany:'+parent]
    if gpu:command+=['--gpus-per-task=1']
    i=call(*command,str(anchor/'scripts/v222-worker.sh'),str(anchor),*sys.argv[4:]).split(';')[0]
    with open(ids,'a') as f:print(i,a,*sys.argv[1:],file=f)
    print('submitted',i)
if __name__=='__main__':main()
