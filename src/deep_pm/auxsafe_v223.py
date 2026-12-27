"""One conditional cohort for v2.23. Only the 33 transient QSO/galaxy projections.

All checkpoints and labels remain signed evidence. A missing signed merge
requires fresh regeneration in an empty work directory, never a stale restart.
No default operation; require A, B, dry and an explicit C digest in separate
allocations. This file is independent of the first projection's frozen code.
"""
from contextlib import closing
from hashlib import sha256
from inspect import getsource
import fcntl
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
DIR='v2.23/private_quality_parts'
NAMES=tuple(f'{DIR}/{i:02}.parquet' for i in range(33))
LABEL=DIR+'/labels.parquet'
MERGED='v2.23/private_quality_frozen.parquet'


def save(audit,tag,payload):
    gate.sealed(audit/('aux-'+tag+'.json'),dict(code=STAMP,body=payload))


def load(audit,tag):
    r=gate.record(audit/('aux-'+tag+'.json'))
    require(r['code']==STAMP==gate.sha(SELF),'changed cohort verifier')
    return r['body']


def same(db,left,right):
    """Exact equality by physical identity and every field, including missing values."""
    require(left in ('stage','regenerated') and right in ('merged','sample'),'unexpected comparisons')
    def profile(table):
        col=db.execute('describe '+table).fetchall()
        schema=[[x[0],x[1]] for x in col]
        require('physical_id' in [x[0] for x in col],'missing anchor')
        n,ids=db.execute(f'select count(*),count(distinct physical_id) from {table}').fetchone()
        require(0<n==ids,'missing or repeated physical source')
        return dict(fields=schema,n=n)
    d=profile(left)
    require(d==profile(right),'unequal columns, field types, or denominators')
    keys=['"'+field.replace('"','""')+'"' for field,_ in d['fields']]
    mismatch=' OR '.join(f'l.{k} IS DISTINCT FROM r.{k}' for k in keys)
    n=db.execute(f'''SELECT count(*) FROM {left} l FULL OUTER JOIN {right} r
                     ON l.physical_id=r.physical_id WHERE {mismatch}''').fetchone()[0]
    require(n==0,'mismatched identities or fields')
    return {**d,'differences':n}


class Recreate:
    """Use the actual generator, directing its final query to a temporary relation."""
    def __init__(self,db):
        self.db=db
    def read_parquet(self,name):
        return self.db.read_parquet(name)
    def execute(self,statement):
        t=re.fullmatch(r"\s*copy\s*\((.*)\)\s*to\s*'regenerated'\s*\(format parquet,compression zstd\)\s*",
                       statement,flags=re.I|re.S)
        require(t is not None,'projection writer changed')
        self.db.execute('create temporary table regenerated as '+t[1])


def equivalent(b,sample,limit):
    import duckdb
    from . import accept_qsafe_v223 as source
    require(sample in NAMES,'unknown sample')
    with closing(duckdb.connect()) as db:
        db.execute("set threads=8; set memory_limit='18GB';set preserve_insertion_order=false;"
                   "set max_temp_directory_size='16GiB'")
        db.execute('set temp_directory=?',[os.environ['TMPDIR']])
        db.read_parquet([str(b/f) for f in NAMES]).create_view('stage')
        db.read_parquet(str(b/MERGED)).create_view('merged')
        totals=same(db,'stage','merged')
        require(totals['n']==limit,'unequal count to original receipts')
        src=b/'v2.23/index'/Path(sample).name
        source.project_part(Recreate(db),src,b/LABEL,'regenerated')
        db.read_parquet(str(b/sample)).create_view('sample')
        replay=same(db,'regenerated','sample')
        return dict(merged=totals,repeated=replay,part=sample,version=duckdb.__version__,
                    generator='accept_qsafe_v223.project_part(index, retained labels); restore in a fresh directory')


def terminal(d,job):
    gate.terminal(d,job)
    jobs={a[0]:a for a in (s.split() for s in (d/'private_jobs.txt').read_text().splitlines()) if a}
    producers={i for i,row in jobs.items() if 'qsafe' in row}
    found={}
    for line in gate.protected_file(d/(job+'.acct')).read_text().splitlines():
        key,name,state,restart=line.split('|')[:4]
        if key not in producers:
            continue
        require(name=='dpm223-qsafe' and not int(restart or 0) and
                state.split()[0] in ('COMPLETED','CANCELLED','TIMEOUT','FAILED','NODE_FAIL','OUT_OF_MEMORY'),
                'producer unresolved')
        found[key]=[name,state,restart]
    require(found.keys()==producers and any(z[1]=='COMPLETED' for z in found.values()),
            'missing signed producer')
    return found


def bindings(b):
    """Keep generation evidence, source parameters, labels and the *whole* merge."""
    from . import accept_qsafe_v223 as source
    d=b/'v2.23'
    join=gate.read(d/'quality_join.json')
    retained=[SELF,Path(source.__file__),Path(source.q.__file__),Path(replay.__file__),
              d/'quality_join.json',d/'quality_held.json',d/'quality_qso.json',b/MERGED,b/LABEL,
              (b/LABEL).with_suffix('.json')]
    retained.extend((b/n).with_suffix('.json') for n in NAMES)
    stamps={}
    for f in retained:
        require(f.resolve()==f and f.is_file(),'unresolved role in evidence')
        stamps[str(f)]=[str(f),gate.sha(f),gate.describe(f)]
    require(stamps[str(b/MERGED)][1]==join['sha'] and stamps[str(Path(source.q.__file__))][1]==source.METRICS,
            'merged comparison or metrics changed')
    ref=join['inputs']
    fns=source.labels,source.project_part,source.freeze
    require(ref['master']==gate.RELEASE and
            sha256(''.join(getsource(f) for f in fns).encode()).hexdigest()==ref['partition'],
            'partition method or reference changed')
    for k in ('qso','held'):
        z=gate.read(d/f'quality_{k}.json')
        require(z['inputs']==ref and z['driver']==gate.sha(Path(source.__file__)) and z['code']==source.METRICS,
                'comparison not finalized')
    lab=gate.read((b/LABEL).with_suffix('.json'))
    require(lab['inputs']==ref and lab['meta']==join['scope'] and lab['sha']==stamps[str(b/LABEL)][1],
            'labels or source changed')
    return stamps


def exact(b,names):
    """The only permitted set has 33 numbered projections, plus retained tickets."""
    stage=b/DIR
    allowed={str(Path(n).with_suffix('.json')) for n in NAMES}
    allowed.update((LABEL,str(Path(LABEL).with_suffix('.json'))))
    require(stage.resolve()==stage and stage.stat().st_uid==os.getuid() and
            not stage.stat().st_mode&0o077,'not a private directory')
    require(set(names)<=set(NAMES) and len(names)==len(set(names)),'inexact path')
    seen=set()
    for path in stage.iterdir():
        gate.protected_file(path)
        seen.add(str(path.relative_to(b)))
    require(seen==allowed|set(names),'incomplete set or unknown staging content')


def a_check(b,audit,job,prior):
    from . import accept_qsafe_v223 as source
    require(not (audit/'aux-A.json').exists(),'already registered')
    require(prior.isdigit(),'expected survey job ID')
    origin=terminal(b/'v2.23',job)
    exact(b,NAMES)
    survey=gate.record(audit/f'census-{prior}.json')
    for tag in ('home','scratch'):
        root=b/f'v2.23/private_inventory_{tag}'
        require(survey[tag]['stamp']==gate.sha(root/'inventory.json') and
                all(t['sha']==gate.sha(root/t['path']) for t in survey[tag]['parts']),'census changed')
    parents=bindings(b)
    ix,paths,ref=source.q.ticket(b)
    ref['partition']=sha256(''.join(getsource(f) for f in
                      (source.labels,source.project_part,source.freeze)).encode()).hexdigest()
    require(ref==gate.read(b/'v2.23/quality_join.json')['inputs'],'no original upstream inputs')
    base=parents[str(b/LABEL)][1]
    items=gate.assemble(b,list(NAMES))
    counts={}
    for obj in items:
        rel=obj['rel']
        receipt=gate.read((b/rel).with_suffix('.json'))
        require(receipt['inputs']==[ref,base,Path(rel).stem] and receipt['sha']==obj['sha'],
                'projection checkpoint mismatch')
        counts[rel]=receipt['meta']
    sample=next(k for k in counts if counts[k]>0)
    result=equivalent(b,sample,sum(counts.values()))
    receipt=dict(producer=origin,retained=parents,n=counts,inventory=seal(survey),survey=prior,comparison=result,
                 upstream=paths,signature=ref)
    plans=gate.plans(b,items)
    checks={k:guard.receipt('A',p,'terminal projections merged exactly by identity; generator replayed',
                             receipt) for k,p in plans.items()}
    save(audit,'A',dict(job=job,evidence=receipt,plans=plans,checks=checks))
    print('AUX_A_OK',result['merged']['n'],sample,result['repeated']['n'],sum(t['blocks']*512 for t in items),
          flush=True)

def clear_alias(b,path):
    f=Path(path)
    require(not any(f==b/n or f in (b/n).parents for n in NAMES),'wrapper covers projections')


def dependencies(b,census):
    graph=gate.dependencies(b,census)
    for k,val in bindings(b).items():
        if k in graph:
            require(graph[k]==val,'signed output mismatch')
        graph[k]=val
    for scope in ('scratch','home'):
        origin=census[scope]
        for part in origin['parts']:
            for rel,old in part['aliases']:
                clear_alias(b,old)
                f=Path(origin['root'])/rel
                if f.is_symlink():
                    clear_alias(b,f.resolve())
    for root,dirs,files in os.walk(b/'v2.23',followlinks=False):
        for name in dirs+files:
            f=Path(root)/name
            if f.is_symlink():
                clear_alias(b,f.resolve())
    token=Path(DIR).name
    for key,(actual,_,stat) in graph.items():
        clear_alias(b,key)
        clear_alias(b,actual)
        path=Path(key)
        if path.suffix=='.json':
            if stat[3]<100*2**20 or path.name in ('private_dependencies.json','private_sql.json','release.json'):
                require(token not in path.read_text(),'upstream projection dependency')
        elif path.suffix=='.py' and path!=SELF and path.name!='accept_qsafe_v223.py':
            require(token not in path.read_text(),'active code refers to projections')
    return graph


def load_a(b,audit,job):
    a=load(audit,'A')
    z=a['evidence']
    require(a['job']!=job and terminal(b/'v2.23',job)==z['producer'] and
            bindings(b)==z['retained'],'producer or retention changed')
    survey=gate.record(audit/f"census-{z['survey']}.json")
    require(seal(survey)==z['inventory'],'inventory differs')
    return a,survey


def current(b,p,graph):
    require(p['root']==str(b) and p['guard']==guard.GUARD and p['items'],'changed registration')
    protected={tuple(v[2][:2]) for v in graph.values()}
    for q in p['items']:
        require(q['rel'] in NAMES and q['kind']=='file' and (q['dev'],q['ino']) not in protected,
                'identity intersects retained materials')
        path=gate.protected_file(b/q['rel'])
        ident=guard.identity(path.lstat())
        require(all(q[k]==value for k,value in ident.items()),'different candidate')
    return protected


def b_check(b,audit,job):
    require(not (audit/'aux-B.json').exists(),'already reviewed')
    a,survey=load_a(b,audit,job)
    exact(b,NAMES)
    graph=dependencies(b,survey)
    names=[]
    for p in a['plans'].values():
        current(b,p,graph)
        names.extend(q['rel'] for q in p['items'])
    require(sorted(names)==list(NAMES),'different batch coverage')
    before=gate.cold(b,audit,'aux-baseline')
    masked=[b/n for n in NAMES]
    manifest=replay.mapping(b,graph,masked)
    negative=replay.mapped_test(b,audit,job,manifest,masked[0],True)
    positive=replay.mapped_test(b,audit,job,manifest,masked[0],False)
    require(positive['result']==before['result'] and graph==dependencies(b,survey),
            'changed state or replay')
    save(audit,'graph-'+job,graph)
    proof=dict(graph=seal(graph),paths=len(graph),tested_missing=seal(sorted(names)),
               before=before,negative=negative,positive=positive,checker=STAMP)
    checks={k:guard.receipt('B',p,'independent reverse scan, required release negative, cohort absent',
                            proof) for k,p in a['plans'].items()}
    save(audit,'B',dict(job=job,checks=checks,evidence=proof))
    print('AUX_B_OK',len(graph),before['result'],flush=True)


def activity(b,job,p):
    active=gate.usage(b,p)
    wanted={(q['dev'],q['ino']) for q in p['items']}
    for proc in Path('/proc').iterdir():
        if not proc.name.isdigit():
            continue
        try:
            if proc.stat().st_uid!=os.getuid():
                continue
            require(DIR not in (proc/'cmdline').read_text(errors='replace'),'active projection job')
            require((proc/'cwd').resolve()!=b/DIR,'active projection folder')
            for row in (proc/'maps').read_text(errors='replace').splitlines():
                fields=row.split(maxsplit=5)
                dev,ino=fields[3:5]
                major,minor=(int(v,16) for v in dev.split(':'))
                require((os.makedev(major,minor),int(ino)) not in wanted,'mapped candidate')
        except (FileNotFoundError,ProcessLookupError):
            continue
    require(str(b/DIR) not in Path('/proc/self/mountinfo').read_text(),'unexpected projection mount')
    return dict(scheduler=gate.scheduler(b/'v2.23',job),usage=active,filesystem=gate.snapshots(b))


def audit_state(b,audit,job,k=None):
    a,survey=load_a(b,audit,job)
    r=load(audit,'B')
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


def rehearse(b,audit,job,k,a,r,graph):
    p=a['plans'][k]
    protected=current(b,p,graph)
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
        if len(args)==2 and args[0]=='A':
            a_check(base,audit,job,args[1])
        elif args==['B']:
            b_check(base,audit,job)
        elif args==['dry']:
            dry_run(base,audit,job)
        elif len(args)==3 and args[0]=='C':
            execute(base,audit,job,*args[1:])
        else:
            raise guard.Refused('expected A SURVEY_ID | B | dry | C pilot|rest RECEIPT_SHA')
    finally:
        os.close(fd)


if __name__=='__main__':
    main(sys.argv[1:])
