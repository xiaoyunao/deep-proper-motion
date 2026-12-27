"""Distinguish an exact predecessor database from the failed index next to it."""
import os, sys, json, fcntl, re, time
from pathlib import Path
from . import pending_v223 as old, accept_guard_v223 as guard
from . import accept_storage_v223 as gate, accept_replay_v223 as replay
from .pending_v223 import (read,save,ATTEMPT,WRAPPER,CAT,INDEX,PART,MEMBERS,
    binding,verify_code,retained_core,guard_aliases,aliases,terminal,paths,
    origin,target,prove_alias,require,seal)
from .auxclose_v223 import wait_exclusive
SELF=Path(__file__)
STAMP=gate.sha(SELF)


def activity(b,p,j):
    wait_exclusive(j)
    return old.activity(b,p,j)


def predecessor(b):
    import duckdb
    f=b/CAT/'catalogue.duckdb'
    reg=b/'v2.4/joint/registration/private_full_coordinate_plan.json'
    require(f.is_file() and f.resolve()==f and not Path(str(f)+'.wal').exists(),'unsafe predecessor')
    predecessor_path=gate.read(reg)['predecessor_index']
    require(Path(predecessor_path).resolve(strict=True)==f,'wrong predecessor')
    with duckdb.connect(str(f),read_only=True) as db:
        sql=dict(db.execute("select view_name, sql from duckdb_views() where not internal and not temporary").fetchall())
        for key in ['science','claims']:
            expected=str(b/INDEX/'*'/(key+'.parquet'))
            require(expected in sql[key],'view is not bound to the accepted index: '+key)
        for stmt in sql.values():
            require(Path(ATTEMPT).name not in stmt and WRAPPER not in stmt and
                    'catalogue/index*' not in stmt and 'catalogue/*' not in stmt,'broad view path')
        require(db.execute('select count(*) from accepted').fetchone()[0]==15858226,'predecessor membership')
    z=dict(plan=gate.sha(reg),views=sql,database=gate.describe(f))
    where=b/'v2.23/private_storage'
    save(where,'bridge-'+os.environ['SLURM_JOB_ID']+'-'+str(time.time_ns()),z)
    return f,reg,predecessor_path,seal(z)


def inspect_plan(p,literal):
    # Only the signed, read-only predecessor field can name this exact retained DB.
    data=gate.read(p)
    require(data.pop('predecessor_index')==literal,'changed exact binding')
    text=json.dumps(data)
    require(not any(s in text for s in [CAT,Path(WRAPPER).parent.name,Path(ATTEMPT).name,
                    'catalogue/*','catalogue/index*']),'additional registration reference')

def keep_graph(b,census,rels):
    """Start independently at the live release and the accepted v2.2 closure."""
    from concurrent.futures import ThreadPoolExecutor
    database,reg,literal,evidence=predecessor(b)
    graph=gate.dependencies(b,census)
    graph[str(database)]=[str(database),None,gate.describe(database)]
    for handler in (old.SELF,Path(__file__)):
        graph[str(handler)]=[str(handler),gate.sha(handler),gate.describe(handler)]
    keep={}
    anchors=binding(b,keep)
    verify_code(b,keep)
    def indexed(core):
        return retained_core(b,core,anchors)[0]
    with ThreadPoolExecutor(max_workers=min(8,int(os.environ['NCPU']))) as pool:
        for refs in pool.map(indexed,sorted({target(k)[0] for k in rels})):
            keep.update(refs)
    for name,row in keep.items():
        if name in graph:
            p,sha,stat=graph[name]
            require(p==row[0] and sha in (None,row[1]) and stat==row[2],'retained graph conflict')
        graph[name]=row
    deny={str(b/t) for t in rels}
    deny.update(str(b/WRAPPER/Path(ATTEMPT).name/key/leaf) for key,leaf in map(target,rels))
    require(len(deny)==2*len(rels),'duplicate candidate')
    guard_aliases(b,rels,aliases(b,census))
    for name,(resolved,_,stamp) in graph.items():
        require(name not in deny and resolved not in deny and
                WRAPPER not in name and WRAPPER not in resolved,'retained object in cleanup path')
        p=Path(name)
        if p in (SELF,old.SELF): continue
        if p==reg:
            inspect_plan(p,literal)
            continue
        if p.suffix in ('.py','.json','.sql','.jsonl','.toml','.yaml','.txt','.sh'):
            old.exclude_references(p)
    for f in replay.EXTRA:
        if f.endswith('.json'):
            old.exclude_references(b/f)
    return graph,keep


def load_state(b,d,job):
    a=read(d,'A')
    p=a['plan']
    proof=a['registration']
    require(a['job']!=job and terminal(b,job)==proof['terminal'] and paths(b)==proof['inventory'],
            'allocation or attempt inventory changed')
    census=gate.record(d/("census-"+proof['survey']+".json"))
    require(seal(census)==proof['census'] and seal(proof)==a['check']['proof']['ledger'],'census mismatch')
    rels=[q['rel'] for q in p['items']]
    require(set(rels)==proof['verified'].keys() and p['root']==str(b) and
            p['guard']==guard.GUARD and rels,'scope mismatch')
    require(prove_alias(b,p)==proof['verified_alias'],'alias binding changed before validation')
    graph,keep=keep_graph(b,census,rels)
    require(all(proof['retained'][name]==row for name,row in keep.items()),'different historical signature')
    protected={tuple(r[2][:2]) for r in graph.values()}
    for q in p['items']:
        key,leaf=target(q['rel'])
        f=b/q['rel']
        require(f.resolve()==f and f.is_file() and q['kind']=='file' and
                (q['dev'],q['ino']) not in protected and q['links']==1 and
                all(q[k]==v for k,v in guard.identity(f.lstat()).items()),'changed or protected candidate')
        replacement=b/INDEX/key/(MEMBERS if leaf==PART else leaf)
        require(str(replacement) in graph and graph[str(replacement)][1]==
                proof['verified'][q['rel']]['replacement'],'missing independent replacement')
        require(origin(proof['terminal'],q['mtime'])==proof['verified'][q['rel']]['step']
                and q['sha']==proof['verified'][q['rel']]['sha'],'different history')
    link=prove_alias(b,p)
    require(link==proof['verified_alias'],'changed alias during validation')
    doc=replay.mapping(b,graph,[b/r for r in rels])
    masked=replay.ReadMap(doc,False)
    for entry in link['items'].values():
        require(masked.classify(os.path.realpath(entry['alternate']))=='excluded',
                'alternate path would bypass absence replay')
    save(d,'alias-'+job+'-'+str(time.time_ns()),dict(alias=seal(link),graph=seal(graph),
         denied=seal(doc['denied']),active=activity(b,p,job)))
    return a,census,graph,protected


def rehearse(b,d,job,token=None):
    a,census,graph,protected=load_state(b,d,job)
    B=read(d,'B')
    p=a['plan']
    rels=sorted(a['registration']['verified'])
    require(job!=B['job'] and STAMP==B['proof']['checker'] and seal(rels)==B['proof']['verified'] and
            graph==read(d,'graph-'+B['job']) and seal(graph)==B['proof']['graph'],'changed B graph')
    proof=dict(active=activity(b,p,job),retained=seal(graph),checker=STAMP,
               producer=a['registration']['terminal'])
    checks=[a['check'],B['check'],guard.receipt('C',p,'present provenance, graph, locks and scheduler',proof)]
    path=d/'pending.jsonl'
    opts=dict(journal=path,active=False,protected=protected)
    dry=guard.run(b,p,checks,**opts)
    if token is None:
        save(d,'dry',dict(job=job,checks=checks,dry=dry))
        print('PENDING_DRY',gate.counts(dry),flush=True)
        return
    old=read(d,'dry')
    require(old['job']!=job and token==seal(p)==old['dry']['batch'] and
            old['checks'][:2]==checks[:2] and gate.counts(dry)==gate.counts(old['dry']),
            'rehearsal changed')
    require(prove_alias(b,p)==a['registration']['verified_alias'] and
            paths(b)==a['registration']['inventory'],'historical paths changed before action')
    guard_aliases(b,rels,aliases(b,census))
    now=activity(b,p,job)
    save(d,'C-'+job,dict(job=job,checks=checks,dry=dry,active=now))
    action=guard.run(b,p,checks,execute=True,dry=dry,**opts)
    rows=[json.loads(r) for r in path.read_text().splitlines()]
    require([r['state'] for r in rows]==['begin']+['intent','removed']*len(rels)+['complete'] and
            rows[-1]['batch']==token and gate.counts(action)==gate.counts(dry) and
            not action['dry_run'],'incomplete journal')
    print('PENDING_ACTION',gate.counts(action),flush=True)
    after=gate.cold(b,d,'early-post')
    require(after['result']==B['proof']['before']['result'] and graph==keep_graph(b,census,rels)[0],
            'post-action result differs')
    expected=a['registration']['inventory']
    for r in rels:
        key,leaf=target(r)
        del expected[key][leaf]
    require(expected==paths(b) and prove_alias(b,p,absent=True)==a['registration']['verified_alias'],
            'other objects or alias changed after action')
    save(d,'post',dict(batch=token,journal=gate.sha(path),actual=action,before=now,after=after,
                       fs=gate.snapshots(b)))
    print('PENDING_POST_OK',after['result'],flush=True)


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


if __name__=='__main__':
    main(sys.argv[1:])
