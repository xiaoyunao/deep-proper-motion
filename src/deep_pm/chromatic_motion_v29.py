"""Finish the frozen negative control population without repeating actual fits."""
import os,sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
from time import monotonic
from hashlib import sha256
import numpy as np
import pandas as pd
from .io import read_summary,digest,save_json
from . import search_motion_v28 as kernel
from . import motion_evidence_v28,motion_partitions_v28,motion_measure_v28
from .chromatic_visits_v29 import SDSS

INCLUSION={'ground':1/8,'Gaia-assisted':1/4}
PARTS=128

def extra_mask(identity,mode):
    rank=pd.util.hash_pandas_object(identity,index=False).to_numpy()%16
    return (rank>0)&(rank<np.where(mode=='gaia_seed',4,2))&(mode!='gaia_holdout')

def stage(b,name):
    top=b/'v2.9'/name
    (top/'v2.8').mkdir(parents=True,exist_ok=True)
    for folder in ['v2.4','v2.5','v2.6','v2.7','v2.8/ground-seeds','v2.8/gaia-opportunity',
                   'v2.8/motion-lineage','v2.8/dcr-registered','v2.8/residuals']:
        src=b/folder
        dest=top/folder
        if not dest.exists():
            dest.symlink_to(src,target_is_directory=True)
        if dest.resolve()!=src.resolve():
            raise ValueError('Incorrect facade binding')
    return top

def price(b):
    root=b/'v2.9'
    assert read_summary(root/'decision.json')['adopted']=='C0'
    work=stage(b,'controls')
    (work/'v2.8/search').mkdir(exist_ok=True)
    ground=b/'v2.8/ground-seeds'
    cfg=read_summary(ground/'summary.json')
    files=[ground/('%02d.parquet'%r['bucket']) for r in cfg['partitions']]
    seeds=pd.concat([pd.read_parquet(p,columns=['physical_id','mode','speed']) for p in files],ignore_index=True)
    g=pd.read_parquet(b/'v2.8/gaia-opportunity/private_opportunities.parquet',columns=['physical_id','mode','speed'])
    g=g.loc[g['mode']=='gaia_seed']
    table=[]
    for label,p in [('ground',seeds),('Gaia-assisted',g)]:
        if not p.physical_id.is_unique:
            raise ValueError('Repeated proposal')
        old=pd.util.hash_pandas_object(p.physical_id,index=False).to_numpy()%16==0
        extra=extra_mask(p.physical_id,p['mode'])
        assert not (extra&old).any()
        table.append(dict(route=label,n=len(p),prior=int(old.sum()),extra=int(extra.sum()),
                     assigned=int((old|extra).sum()),q=INCLUSION[label],
                     poisson_upper_if_zero=float(-np.log(.025)/(INCLUSION[label]*(3569 if label=='ground' else 1832)))))
    reg=b/'v2.4/joint/registration/private_full_coordinate_plan.json'
    rows=read_summary(reg)['cores']
    cost=[(e['core'],read_summary(b/'v2.8/search'/(e['core']+'.json'))['input_bytes']) for e in rows]
    save_json(root/'private_null_cost.json',dict(bytes_by_origin=cost,baseline=digest(reg)))
    save_json(root/'power.json',dict(proposals=table,origins=len(rows),input_bytes=sum(n for _,n in cost),
       calibration=digest(root/'decision.json'),cost_sha=digest(root/'private_null_cost.json'),
       rule='All input speeds; preserve prior controls; new hash residues 1 ground and 1,2,3 assisted; max of two 97.5% Poisson upper counts divided by q and unique actual offers, gate 0.01.'))
    print(table,flush=True)

def scan(b,part,parts,workers):
    root=b/'v2.9'
    top=root/'controls'
    out=top/'v2.8/search'
    plan=read_summary(root/'power.json')
    assert plan['calibration']==digest(root/'decision.json') and plan['cost_sha']==digest(root/'private_null_cost.json')
    cost=dict(read_summary(root/'private_null_cost.json')['bytes_by_origin'])
    registered=read_summary(b/'v2.4/joint/registration/private_full_coordinate_plan.json')['cores']
    entries=sorted(registered,key=lambda e:-cost[e['core']])[part::parts]
    tasks=[dict(e,_extra_controls=True,_control_plan=digest(root/'power.json'),_output_dir=str(out)) for e in entries]
    kernel.initialize(b)
    start=monotonic()
    from .dense_search_v28 import prepare,combine
    dense=[e for e in tasks if (b/'v2.8/dense-tail'/e['core']/'chunks.json').exists()]
    todo=[e for e in tasks if e not in dense]
    folder=top/'v2.8/dense-tail'
    with ProcessPoolExecutor(max_workers=workers) as pool:
        ranges=[]
        for e in dense:
            if not (out/(e['core']+'.json')).exists():
                ranges+=prepare((e,folder,120000))
        pending=[pool.submit(kernel.search,e) for e in ranges+todo]
        for i,fut in enumerate(as_completed(pending)):
            fut.result()
            if i%500==0: print('Checked',i,len(pending),flush=True)
    for e in dense:
        if not (out/(e['core']+'.json')).exists():
            combine(top,folder,e,monotonic()-start)
    for e in tasks:
        receipt=read_summary(out/(e['core']+'.json'))
        if receipt['binding']['plan']!=e['_control_plan']:
            raise ValueError('Changed control probability')
    print('Completed',len(tasks),flush=True)

def assess(b,workers):
    top=b/'v2.9/controls'
    motion_evidence_v28.setup(top)
    motion_partitions_v28.run(top,PARTS)
    where=top/'v2.8/motion-evidence'
    inputs=[where/'fit-inputs/manifest.json',Path(motion_measure_v28.__file__),
            Path(__file__).with_name('motion_refit_v28.py'),b/'v2.9/power.json']
    signature=sha256(''.join(map(digest,inputs)).encode()).hexdigest()
    policy=digest(Path('configs/target_selection_v27.toml'))
    kernel.context(b)
    jobs=[(b,where,i,PARTS,policy,str(SDSS),signature) for i in range(PARTS)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        counts=list(pool.map(motion_measure_v28.run_bucket,jobs))
    print('New testable trials',sum(counts))

if __name__=='__main__':
    assert os.environ.get('SLURM_JOB_ID')
    {'price':price,'scan':scan,'assess':assess}[sys.argv[1]](
        Path(os.environ['PSCRATCH'])/'deep-proper-motion',*map(int,sys.argv[2:]))
