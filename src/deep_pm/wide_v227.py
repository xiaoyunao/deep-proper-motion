"""Cooperative batch production. One network per signed cohort of adjacent origins.
Worker claims are exclusive, and only the sealing job may replace the private entry.
"""
import fcntl,sys,time,gc,traceback,os,resource,hashlib
from pathlib import Path
from multiprocessing import get_context
from . import produce_v227 as prod
from .wideindex_v227 import WIDE, ticket, read_summary, save_json, verified, guard, pd, np, digest, read, clean, U
from .roster_v226 import D,P
ROOT=prod.ROOT

def plan():
    return read_summary(verified(WIDE/'roster.json',(WIDE/'roster.sha256').read_text().strip()))

def groups(f):
    # Neighbour origins stay together. Only exceptionally long origins span pieces.
    v=f.nfit.to_numpy(dtype='int64').cumsum()
    br=np.r_[0,np.flatnonzero(f.origin.values[1:]!=f.origin.values[:-1])+1,len(f)]
    i=0
    while i<len(v):
        j=np.searchsorted(v,(int(v[i-1]) if i else 0)+2400000,side='right')
        j=min(j,i+240000)
        b=br[np.searchsorted(br,j,side='right')-1]
        if b>i:j=b
        assert j>i
        yield (i,j)
        i=j

def inputs(d,partitions,f):
    work=[]
    for i,(l,h) in enumerate(partitions):
        sub=d/str(i);sub.mkdir(exist_ok=True)
        work.append((sub,f.iloc[l:h],i==0))
    lanes=2 if len(work)>1 and prod.N>=38 else 1
    kids=[]
    for k in range(lanes):
        selected=[row for row in work[k::lanes] if not (row[0]/'read.json').is_file()]
        if not selected:continue
        child=get_context('fork').Process(target=prod._lane,args=(selected,prod.N//lanes-1,k))
        child.start();kids.append(child)
    for child in kids:child.join()
    if any(x.exitcode for x in kids):raise RuntimeError('recoverable intake failure')
    sources=[];size=0
    for sub,g,check in work:
        m=prod.obtain(sub,g,check)
        sources.append(digest(sub/'read.json'));size+=m['bytes']
        assert verified(sub/'visits.parquet',m['panel'])
    return [t[0] for t in work],sources,size

def batch(key):
    prod.START=prod.clock()
    ticks=dict(start=prod.at())
    guard()
    m=plan()
    slot=m['remaining'][key];k=slot['k']
    d=ROOT/key;d.mkdir(exist_ok=True)
    if (d/'complete.json').exists():return
    os.environ['TMPDIR']=str(Path(os.environ['TMPDIR'])/key)
    Path(os.environ['TMPDIR']).mkdir(exist_ok=True)
    init=d/'planned.json'
    facts=dict(plan=digest(WIDE/'roster.json'),key=key,signature=ticket(slot),prior=m['signed'])
    if init.exists():assert read_summary(init)==facts
    else:save_json(init,facts)
    # No second visit cache in the wide stage. Checkpoints are complete panel files.
    original=prod.ingest.pack
    def pack(data,p):
        if p.parent.name=='byorigin':return None
        return original(data,p)
    prod.ingest.pack=pack
    prod.r.base()
    prod.LAW=read('v226_error')['law']
    f=pd.concat([pd.read_parquet(verified(WIDE/p,h)) for p,h in slot['inputs'].items()],ignore_index=True)
    if 'wid' in f:f=f.drop(columns='wid')
    f=f.sort_values(['origin','physical_id']).reset_index(drop=True)
    assert len(f)==slot['n'] and f.nfit.sum()==slot['visits'] and f.physical_id.is_unique and f.component.eq(k).all()
    slices=list(groups(f))
    ticks['roster']=prod.at()
    prod.trace('targets',key,k,len(f),int(f.nfit.sum()),len(slices))
    paths,sources,size=inputs(d,slices,f)
    ticks['raw']=prod.at()
    knots=prod.network(d,paths,False,k,True)
    ticks['grid']=prod.at()
    bind=d/f'component_{k}.json'
    nodes=digest(bind) if bind.exists() else None
    parts={}
    for i,((l,h),path) in enumerate(zip(slices,paths)):
        start=prod.clock()
        file=path/'catalogue.parquet';sign=path/'part.json'
        a=f.iloc[l:h]
        if sign.exists():
            z=read_summary(sign)
            assert z['input']==sources[i] and z['network']==nodes
            ids=prod.receipt(d,z)
        else:
            g,stats=prod.solve_piece(a,path,i==0)
            z=dict(path=str(file.relative_to(U)),input=sources[i],network=nodes,
                cells=sorted(map(int,a.owner_cell.unique())),sha256=prod.pack(g,file),**prod.roll(g),**stats)
            z['fit_write']=prod.clock()-start
            z['bytes']=file.stat().st_size
            ids=prod.receipt(d,z)
            z['readback']=prod.clock()-start-z['fit_write']
            del g
        assert set(ids)==set(a.physical_id)
        if not sign.exists():save_json(sign,clean(z))
        parts[key+'-'+str(i)]=z
        prod.trace('fit',key,i,len(ids),prod.at())
        gc.collect()
    ticks['write']=prod.at()
    info=dict(parts=parts,cells=sorted(map(int,f.owner_cell.unique())),n=len(f),visits=int(f.nfit.sum()),
        component=k,roster=facts,knots=knots,read=size,sources=f.origin.nunique(),early_scans=f.run.nunique(),
        network=nodes,parent=m['control'],allocation=os.environ['SLURM_JOB_ID'],times=ticks,anchors=read('v227_plan')['anchors'],
        code={p.name:digest(p) for p in [Path(__file__),Path(prod.__file__),Path(prod.r.__file__),
            Path(prod.ingest.__file__),Path(prod.grid.__file__)]},W=digest(P/'error.json'),legacy=digest(D/'T_positions.json'))
    save_json(d/'complete.json',clean(info))
    prod.trace('signed',key,len(f),len(parts))

def run(lanes,stage,*requested):
    guard()
    m=plan()['remaining']
    jobs=sorted(m,key=lambda i:(-m[i]['visits'],i))
    if stage=='small':
        jobs=[min((i for i in jobs if m[i]['k']==k),key=lambda i:m[i]['visits']) for k in [1,2,3]]
    elif stage=='selected':
        jobs=list(requested)
    elif stage=='all':
        assert all((ROOT/min((i for i in jobs if m[i]['k']==k),key=lambda i:m[i]['visits'])/'complete.json').exists() for k in [1,2,3])
    else:raise ValueError(stage)
    parent=os.environ['SLURM_JOB_ID']
    scratch=U/'tmp'/parent
    count=bad=0
    for key in jobs:
        if (ROOT/key/'complete.json').is_file():continue
        lock=scratch/(key+'.claim')
        if lock.exists():continue
        left=float(os.environ['WIDE_DEADLINE'])-time.time()
        slot=m[key]
        forecast=175+slot['visits']*3.3e-5+slot['origins']*1.2
        if count and left<forecast:continue
        try:
            lock.touch(exist_ok=False)
        except FileExistsError:continue
        print('claim',key,os.environ.get('SLURM_PROCID'),int(left),flush=True)
        child=get_context('fork').Process(target=batch,args=(key,))
        child.start();child.join()
        count+=1
        if child.exitcode:
            print('failure',key,child.exitcode,flush=True)
            bad+=1
            if bad>=2:break
    print('finished',os.environ.get('SLURM_PROCID'),count,bad,flush=True)
    if bad:sys.exit(1)
if __name__=='__main__':run(*sys.argv[1:])
