"""B only. Joint absence of ALL reviewed batches, one paired cold read + negative."""
import os, sys, fcntl
from pathlib import Path
from . import accept_storage_v223 as g, accept_replay_v223 as r
from . import facade_v223 as sp, lineage_v223 as early
from .accept_guard_v223 import require, receipt, seal

def scan(b,d,j,kinds):
    out={}
    for kind in kinds:
        path=d/('B.json' if kind=='keys' else kind+'-B.json')
        require(not os.path.lexists(path),'already signed')
        if kind=='spill':
            a,c,graph,_,via=sp.initial(b,d,j)
        else:
            a,c,graph,_=early.load_state(b,d,j)
            via={}
        plans={'one':a['plan']}
        out[kind]=plans,graph,via
        print('backtracked',kind,len(graph),flush=True)
    return out

def main(b,d,j,kinds):
    require(kinds and len(set(kinds))==len(kinds) and set(kinds)<={'spill','pending'},'invalid cohort')
    records=scan(b,d,j,kinds)
    allpaths={}; excluded=[]; aliases=[]
    for k,(plans,graph,via) in records.items():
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
    for k,(plans,graph,via) in records.items():
        names=sorted(x['rel'] for p in plans.values() for x in p['items'])
        proof=dict(before=before,negative=neg,positive=pos,paths=len(graph),graph=seal(graph),
                   verifier=g.sha(Path(r.__file__)),joint_checker=m,absence=seal(doc['denied']),
                   tested_missing=seal(names),verified=seal(names),joint_count=len(excluded))
        tag='identical results with the entire candidate union absent, signed release negative, native trace'
        mod=dict(spill=sp,pending=early)[k]
        proof.update(checker=mod.STAMP,facades=via)
        mod.save(d,'graph-'+j,graph)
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
