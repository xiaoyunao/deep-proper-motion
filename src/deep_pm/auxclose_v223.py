"""Rehearse and execute only the signed projections, with the same reverse scan as joint B."""
from pathlib import Path
import os, sys, json, fcntl, re, time, subprocess
from . import accept_guard_v223 as guard, accept_storage_v223 as gate, cohort_v223 as joint
from .accept_guard_v223 import require, seal
from .auxsafe_v223 import (NAMES,load,load_a,exact,current,activity,save,terminal)
from .cohort_v223 import aux_graph as dependencies
STAMP=gate.sha(Path(__file__))

def audit_state(b,audit,job,k=None):
    a,survey=load_a(b,audit,job)
    r=load(audit,'B')
    require(r['evidence']['joint_checker']==gate.sha(Path(joint.__file__)),'joint B reader changed')
    graph=dependencies(b,survey)
    require(r['job']!=job and seal(graph)==r['evidence']['graph'] and
            graph==load(audit,'graph-'+r['job']),'retained graph or job changed')
    names=set(NAMES)
    if k=='rest':
        pilot=load(audit,'post-pilot')
        require(pilot['after']['result']==r['evidence']['before']['result'] and
                pilot['batch']==seal(a['plans']['pilot']) and
                gate.sha(audit/'aux-pilot.jsonl')==pilot['journal'],'pilot incomplete')
        names-={q['rel'] for q in a['plans']['pilot']['items']}
    exact(b,names)
    return a,r,graph,survey


def wait_exclusive(job):
    """Wait at most two minutes for unrelated short jobs. Recheck in activity()."""
    for tick in range(9):
        current=subprocess.check_output(['squeue','-rh','-u',os.environ['USER'],
                  '-o','%i|%j|%T|%Z'],text=True,timeout=15)
        if len(current.splitlines())==1:
            gate.only_self(current,job)
            return
        if not tick:print('Competing allocation. Awaiting an exclusive interval.',flush=True)
        if tick<8:time.sleep(15)
    raise guard.Refused('no idle interval')


def rehearse(b,audit,job,k,a,r,graph):
    p=a['plans'][k]
    protected=current(b,p,graph)
    wait_exclusive(job)
    evidence=dict(retained=r['evidence']['graph'],current=activity(b,job,p),code=STAMP)
    checks=[a['checks'][k],r['checks'][k],
            guard.receipt('C',p,'fresh protected graph, allocations, process/file/mount checks',evidence)]
    opts=dict(active=False,protected=protected,journal=audit/('aux-'+k+'.jsonl'))
    dry=guard.run(b,p,checks,**opts)
    return checks,opts,dry


def dry_run(b,audit,job):
    require(not (audit/'aux-dry.json').exists(),'dry-run exists')
    a,r,graph,_=audit_state(b,audit,job)
    work={}
    for k in gate.SETS:
        checks,_,dry=rehearse(b,audit,job,k,a,r,graph)
        work[k]=dict(checks=checks,dry=dry)
        print('AUX_DRY',k,gate.counts(dry),flush=True)
    save(audit,'dry',dict(job=job,work=work))


def execute(b,audit,job,k,token):
    require(k in gate.SETS and re.fullmatch('[0-9a-f]{64}',token),'explicit dry-run digest required')
    ledger=audit/('aux-'+k+'.jsonl')
    require(not os.path.lexists(ledger),'already attempted')
    rehearsal=load(audit,'dry')
    require(rehearsal['job']!=job,'new allocation required')
    prev=rehearsal['work'][k]
    a,r,graph,survey=audit_state(b,audit,job,k)
    p=a['plans'][k]
    require(seal(p)==token==prev['dry']['batch'],'batch digest differs')
    checks,opts,dry=rehearse(b,audit,job,k,a,r,graph)
    require(gate.counts(dry)==gate.counts(prev['dry']) and checks[:2]==prev['checks'][:2],
            'changed from rehearsal')
    record=dict(activity=activity(b,job,p),checks=checks,dry=dry,producer=terminal(b/'v2.23',job))
    save(audit,'C-'+k+'-'+job,record)
    actual=guard.run(b,p,checks,execute=True,dry=dry,**opts)
    events=[json.loads(s) for s in ledger.read_text().splitlines()]
    require(gate.counts(actual)==gate.counts(dry) and not actual['dry_run'] and
            events[-1]['state']=='complete' and events[-1]['batch']==token and
            sum(r['state']=='removed' for r in events)==actual['count'],'incomplete journal or batch')
    print('AUX_ACTION',k,gate.counts(actual),flush=True)
    after=gate.cold(b,audit,'aux-post-'+k)
    require(after['result']==r['evidence']['before']['result'] and
            dependencies(b,survey)==graph,'post-action dependency difference')
    exact(b,[q['rel'] for q in a['plans']['rest']['items']] if k=='pilot' else [])
    save(audit,'post-'+k,dict(batch=token,actual=actual,journal=gate.sha(ledger),before=record['activity'],
                              after=after,filesystem=gate.snapshots(b)))
    print('AUX_POST_OK',k,after['result'],flush=True)


def main(args):
    os.umask(0o077)
    job=os.environ.get('SLURM_JOB_ID','')
    require(__debug__ and job.isdigit() and sys.platform=='linux','NERSC allocation required')
    base=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    w=base/'v2.23'
    audit=w/'private_storage'
    require(w.resolve()==w and (w/'run').resolve()==Path.cwd() and audit.resolve()==audit and
            audit.stat().st_uid==os.getuid() and not audit.stat().st_mode&0o077,'unverified runtime')
    fd=os.open(audit/'gate.lock',os.O_RDWR|os.O_CREAT|os.O_NOFOLLOW,0o600)
    try:
        fcntl.flock(fd,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if args==['dry']:
            dry_run(base,audit,job)
        elif len(args)==3 and args[0]=='C':
            execute(base,audit,job,*args[1:])
        else:
            raise guard.Refused('expected dry | C pilot|rest RECEIPT_SHA')
    finally:
        os.close(fd)


if __name__=='__main__':
    main(sys.argv[1:])
