"""One serialized shared-CPU parent at a time. Private receipts only."""
import fcntl,os,sys,re,json,math,subprocess,uuid
from pathlib import Path
def call(*argv):
    return subprocess.check_output(argv,text=True).strip()
def hours(t):
    days,_,hm=t.rpartition('-')
    return int(days or 0)*24+sum(float(x)*60**(i-2) for i,x in enumerate(reversed(hm.split(':'))))
def rate(q):
    return 4 if "premium" in q else 2 if q=="high" else 1
def main():
    if not __debug__:raise RuntimeError('assertions required')
    os.umask(0o077)
    root=Path(os.environ['PSCRATCH'])/'deep-proper-motion/v2.30'
    assert Path.cwd()==root/'run'
    account=os.environ['DPM_ACCOUNT']
    lock=open(root/'journal.lock','a')
    fcntl.flock(lock,fcntl.LOCK_EX)
    now=call('date','-Is')
    phase=sys.argv[1]
    records={x['Project']:x for x in json.loads(call('iris','user','--json'))}
    stats={}; detail={}
    for a in (account,account+'_g'):
        x=records[a]
        raw=[x['Allocated'+k]-x['Charged'+k] for k in ('(user)','')]
        queue=call('squeue','-rh','-A',a,'-o','%i|%u|%l|%D|%q|%T|%C|%b').splitlines()
        hist=call('sacct','-X','-nP','-a','-A',a,'-S','now-24hours','-o','jobid,user,elapsedraw,allocnodes,state,qos,alloctres,timelimitraw,restarts').splitlines()
        done=set();cost=[0.,0.];cost2=[0.,0.]
        for line in queue:
            i,user,t,n,q,*_=line.split('|')
            if i in done:continue
            bound=hours(t)*int(n)*rate(q);done.add(i)
            cost[1]+=bound
            if user==os.environ['USER']:cost[0]+=bound
        for line in hist:
            i,user,t,n,state,q,*_=line.split('|')
            if i in done or state in ('PENDING','RUNNING','CONFIGURING','COMPLETING'):continue
            bound=int(t)*int(n or 0)*rate(q)/3600;done.add(i)
            cost2[1]+=bound
            if user==os.environ['USER']:cost2[0]+=bound
        stats[a]=dict(raw=raw,q=cost,recent=cost2,safe=max(0,min(x-y-z for x,y,z in zip(raw,cost,cost2))))
        detail[a]=(queue,hist)
    print(now,stats,flush=True)
    parents=call('sacct','-X','-nP','-S','2026-12-31T07:27:31','-o','jobid,jobname%60,account,qos,elapsedraw,alloctres,state,timelimitraw,restarts,workdir%250').splitlines()
    seen=set();taken=pilot=other=0.;j=[]
    registered=root/'jobs'
    known={t.split()[0] for t in registered.read_text().splitlines()} if registered.exists() else set()
    live=call('squeue','-hu',os.environ['USER'],'-o','%i|%j|%T')
    assert 'dpm230' not in live,live
    other_pool=0.; ongoing=0.
    for line in parents:
        i,n,a,q,t,tres,state,tl,tries,wd=line.split('|')
        if a!=account or i in seen:continue
        seen.add(i)
        if state in ("PENDING","RUNNING","CONFIGURING","COMPLETING"):
            assert not n.startswith("dpm230")
            if not any(x and (wd==x.rstrip('/') or wd.startswith(x.rstrip('/')+'/')) for x in os.environ.get('DPM_VERIFIED_OTHER_PREFIX','').split(':')):ongoing+=int(tl)/60
            continue
        assert state.startswith(('COMPLETED','FAILED','TIMEOUT','CANCELLED','OUT_OF_MEMORY','NODE_FAIL','PREEMPTED')),state
        units=int(dict(s.split('=',1) for s in tres.split(',') if '=' in s).get('billing',0))
        assert units>0 or int(t)==0
        bill=units*int(t)*rate(q)/921600
        if n.startswith('dpm230-'):
            assert q=='shared_interactive' and int(tries or 0)==0 and i in known
            taken+=bill
            if n.startswith('dpm230-pilot'):pilot+=bill
            j.append([n[7:],state,int(t),units,bill])
        elif any(x and (wd==x.rstrip('/') or wd.startswith(x.rstrip('/')+'/')) for x in os.environ.get('DPM_VERIFIED_OTHER_PREFIX','').split(':')):other_pool+=bill
        else:other+=bill
    other+=ongoing
    assert known<=seen
    regular=2.6837760416666625
    cap=max(0,min(0.6837760416666625,regular-2-other,1.2,stats[account]['safe']*.1))
    file=root/'cap'
    if file.exists():cap=min(cap,float(file.read_text()))
    if cap>0:file.write_text(str(cap))
    quota=call('showquota','-B',os.environ['DPM_QUOTA_PROJECT'])
    x=re.search(r'pscratch\s*\|\s*([.0-9]+)B.*?%\s*\|\s*([.0-9]+)',quota)
    size=int(call('du','-sk',str(root)).split()[0])
    items=len(call('find',str(root)).splitlines())
    print('used,other,cap,pilot,KiB,items',taken,other,cap,pilot,size,items,flush=True)
    rec=dict(time=now,live=list(stats.values()),jobs=j,spent=taken,other=other,cap=cap,pilot=pilot,kib=size,items=items,unrelated=other_pool,remaining=regular-other-taken)
    with open(root/'private_audit.jsonl','a') as f:print(json.dumps([rec,parents,quota,detail]),file=f)
    with open(root/'bills.jsonl','a') as f:print(json.dumps(rec),file=f)
    if phase=='status':return
    assert re.fullmatch(r'[a-z0-9_]+',phase)
    mins,c,gib,n=map(int,sys.argv[2:6])
    assert 1<=mins<=60 and 1<=c<=64 and 0<gib<=50 and n>0
    assert float(x[1])+(gib+500)*2**30<20*2**40 and float(x[2])+200000+n<=10000000
    assert size+gib*2**20<=50*2**20 and items+n<=5000
    limit=c*(mins*60+20)/460800
    assert taken+limit<=cap-(0 if phase.startswith('final') else .15*0.6837760416666625)
    if phase.startswith('pilot'):assert pilot+limit<=min(.03,.10*cap)
    key=root/('intent-'+phase)
    with key.open('x') as f:
        print(json.dumps([str(uuid.uuid4()),rec,sys.argv,limit]),file=f,flush=True)
        os.fsync(f.fileno())
    subprocess.check_call(['salloc','-A',account,'-C','cpu','-q','shared_interactive','-t',str(mins),'-N1','-n1','-c',str(c*2),'-J','dpm230-'+phase,'bash','worker.sh',phase,str(c),str(mins)])
if __name__=='__main__':main()
