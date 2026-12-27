"""B only. Joint absence of ALL reviewed batches, one paired cold read + negative."""
import os, sys, fcntl
from pathlib import Path
from . import accept_storage_v223 as g, accept_replay_v223 as r
from . import auxsafe_v223 as aux, spillsafe_v223 as sp, pending_v223 as early
from .accept_guard_v223 import require, receipt, seal

def aux_graph(b,census):
    # All leaf paths and parents are fixed within a scan. Membership in
    # their union is equivalent to checking every parent chain for each alias.
    blocked={x for n in aux.NAMES for x in [b/n,*(b/n).parents]}
    def clear_alias(root,path):
        require(root==b and Path(path) not in blocked,'wrapper covers projections')
    graph=g.dependencies(b,census)
    for k,val in aux.bindings(b).items():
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
    token=Path(aux.DIR).name
    for key,(actual,_,stat) in graph.items():
        clear_alias(b,key)
        clear_alias(b,actual)
        path=Path(key)
        if path.suffix=='.json':
            if stat[3]<100*2**20 or path.name in ('private_dependencies.json','private_sql.json','release.json'):
                require(token not in path.read_text(),'upstream projection dependency')
        elif path.suffix=='.py' and path!=aux.SELF and path.name!='accept_qsafe_v223.py':
            require(token not in path.read_text(),'active code refers to projections')
    return graph


def scan(b,d,j,kinds):
    out={}
    for kind in kinds:
        path=d/('B.json' if kind=='keys' else kind+'-B.json')
        require(not os.path.lexists(path),'already signed')
        if kind=='keys':
            a,c=g.initial(b,d,j)
            graph=g.dependencies(b,c)
            plans=a['plans']
            names={item['rel'] for p in plans.values() for item in p['items']}
            require(set(g.inspect_names(b))==names,'different keyset')
            for p in plans.values():
                g.exact_plan(b,p)
        elif kind=='aux':
            a,c=aux.load_a(b,d,j)
            aux.exact(b,aux.NAMES)
            graph=aux_graph(b,c)
            plans=a['plans']
            for p in plans.values():aux.current(b,p,graph)
            require(sorted(q['rel'] for p in plans.values() for q in p['items'])==list(aux.NAMES),'incomplete union')
        else:
            a,c,graph,_=(sp.initial if kind=='spill' else early.load_state)(b,d,j)
            plans={'one':a['plan']}
        out[kind]=plans,graph
        print('backtracked',kind,len(graph),flush=True)
    return out

def main(b,d,j,kinds):
    require(kinds and len(set(kinds))==len(kinds) and set(kinds)<={'keys','aux','spill','pending'},'invalid cohort')
    records=scan(b,d,j,kinds)
    allpaths={}; excluded=[]; aliases=[]
    for k,(plans,graph) in records.items():
        for path,row in graph.items():
            if path in allpaths:
                old=allpaths[path]
                require(row[0]==old[0] and row[2]==old[2] and
                        (None in (row[1],old[1]) or row[1]==old[1]),'conflicting support')
            allpaths[path]=row
        for plan in plans.values():
            for x in plan['items']:
                excluded.append(b/x['rel'])
                aliases.append((x['dev'],x['ino']))
    require(len(set(excluded))==len(set(aliases))==len(excluded)>0,'duplicate')
    require(set(aliases).isdisjoint(tuple(x[2][:2]) for x in allpaths.values()),'shared backing file')
    doc=r.mapping(b,allpaths,excluded)
    m=g.sha(Path(__file__))
    print('joint replay',len(excluded),'release-denial test',flush=True)
    neg=r.mapped_test(b,d,j,doc,excluded[0],True)
    print('required release correctly blocked, reading retained inputs',flush=True)
    pos=r.mapped_test(b,d,j,doc,excluded[0],False)
    before=g.cold(b,d,'joint-unmasked')
    require(before['result']==pos['result']==g.sha(b/'v2.23/receipts/cold.json'),'different cold read')
    require(scan(b,d,j,kinds)==records and g.sha(Path(__file__))==m,'cohort changed during replay')
    for k,(plans,graph) in records.items():
        names=sorted(x['rel'] for p in plans.values() for x in p['items'])
        proof=dict(before=before,negative=neg,positive=pos,paths=len(graph),graph=seal(graph),
                   verifier=g.sha(Path(r.__file__)),joint_checker=m,absence=seal(doc['denied']),
                   tested_missing=seal(names),verified=seal(names),joint_count=len(excluded))
        tag='identical results with the entire candidate union absent, signed release negative, native trace'
        if k=='keys':
            proof['graph_file']='mapped-graph-'+j+'.json'
            g.sealed(d/proof['graph_file'],graph)
            g.sealed(d/'B.json',dict(job=j,checks={t:receipt('B',p,tag,proof) for t,p in plans.items()},evidence=proof))
        else:
            mod=dict(aux=aux,spill=sp,pending=early)[k]
            proof['checker']=mod.STAMP
            mod.save(d,'graph-'+j,graph)
            if k=='aux':
                mod.save(d,'B',dict(job=j,checks={t:receipt('B',p,tag,proof) for t,p in plans.items()},evidence=proof))
            else:
                mod.save(d,'B',dict(job=j,check=receipt('B',plans['one'],tag,proof),proof=proof))
    print('B_OK',len(allpaths),pos['result'],pos['method'],pos['read_count'],kinds,flush=True)

if __name__=='__main__':
    j=os.environ['SLURM_JOB_ID']
    b=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    d=b/'v2.23/private_storage'
    require(__debug__ and j.isdigit() and d.resolve()==d and d.stat().st_uid==os.getuid() and
            not d.stat().st_mode&0o077 and Path.cwd()==b/'v2.23/run','unexpected job scope')
    fd=os.open(d/'gate.lock',os.O_RDWR|os.O_NOFOLLOW)
    try:
        fcntl.flock(fd,fcntl.LOCK_EX|fcntl.LOCK_NB)
        main(b,d,j,sys.argv[1:])
    finally:os.close(fd)
