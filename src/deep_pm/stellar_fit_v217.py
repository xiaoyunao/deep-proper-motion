"""Frozen v2.16 J/L controls and a transported perturbation of production J.

Execution is private. Each signed visit is reused once per method, including
visits without local support (zero addition). Never replace a whole-trajectory
J/L control with a partial local fit.
"""
import hashlib
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from . import stellar_early_v216 as old, stellar_scores_v217 as scores
from . import stellar_cluster_v216 as cluster
from .stellar_readout_v216 import overlap
from .io import read_summary, save_json, digest

D=old.B/'v2.17'
STAGES=('dev','new','fresh')
LABELS=['test','held','QSO','HLC','GPS1+','cluster']
HISTORY=(old.W,old.V,old.O/'expanded',old.OUT)
DATA=['sid','sample','night','sigma_east_mas','sigma_north_mas','kind','r']


def write_table(t,path):
    tmp=path.with_suffix('.partial')
    t.to_parquet(tmp,index=False)
    tmp.replace(path)


def members(f):
    cols=['physical_id','group','detection_id','triplet']
    return hashlib.sha256(pd.util.hash_pandas_object(f[cols],index=False).values.tobytes()).hexdigest()


def unseen(f,roots=HISTORY):
    """Exclude historical physical/Gaia identities; label shared nights, runs and exposures."""
    pool={k:set(f[k].dropna().unique()) for k in ('physical_id','gid','night','group')}
    seen={k:set() for k in pool}
    runs=set()
    for root in roots:
        for batch in pq.ParquetFile(root/'private_join.parquet').iter_batches(
                columns=list(pool),batch_size=500000,use_threads=False):
            for k in pool:
                h=batch.column(k).unique().to_pylist()
                seen[k].update(pool[k].intersection(h))
                if k=='group':
                    runs.update(x.rsplit(':',1)[0] for x in h if x and x.startswith('SDSS:'))
    f['newnight']=~f.night.isin(seen['night'])
    f['newgroup']=~f.group.isin(seen['group'])
    f['newrun']=~f.group.str.rsplit(':',n=1).str[0].isin(runs)
    collision=f.physical_id.isin(seen['physical_id'])|f.gid.isin(seen['gid']-{'',None})
    return ~collision.groupby(f.sid).transform('any')


def transported(g,k,lookup):
    """Use the local EN Jacobian for both mean and synchronous draw perturbations."""
    old.setup_targets(g)
    m=old.prod.CTX[1][k]
    base,t,c,j,d,photo=old.apply(g,m,old.prod.CTX[2])
    gi=g.gi0.to_numpy(int)
    y=old.ker.xy(g,'j')
    np.testing.assert_allclose(base-(m[2][gi]-old.prod.CTX[-1][k][2][gi]),y,rtol=0,atol=1e-5)
    shift,draws=lookup(g,k)
    if shift.shape!=(len(g),2) or draws.shape!=(len(g),48,2):
        raise ValueError('Unexpected field shape')
    if not (np.isfinite(shift).all() and np.isfinite(draws).all()):
        raise ValueError('Non-finite field contribution')
    effect=-(j@shift[...,None])[...,0]
    y=y+effect
    noise=m[3][gi]+draws@j.transpose(0,2,1)
    prior=j@g[old.GP].to_numpy().reshape(-1,2,5)
    truth=g[['dxe','dxn']].to_numpy()
    ext=g[['other_e','other_n']].to_numpy()
    data={key:g[key].to_numpy() for key in DATA}
    idx=np.r_[g.index[~g.sid.duplicated()],len(g)]
    changed=np.any(shift!=0,axis=1)
    rec=[]
    for lo,hi in zip(idx,idx[1:]):
        s=slice(lo,hi)
        if hi-lo<2 or np.ptp(t[s])<=0:continue
        label=data['sample'][lo]
        a=truth[s] if label=='test' else None
        fit,pm,u=old.trial(t[s],y[s],c[s],m[0],a)
        gg={key:v[s] for key,v in data.items()}
        e=old.var.variance(gg,t[s],fit,u,j[s],noise[s],d[s],photo[s],
                           prior[s] if a is not None else None,old.MODEL)
        if label in ('HLC','GPS1+'):pm=pm-ext[lo]
        se,sn=np.sqrt(e['cov'][::3])
        # Linear response at T final weights. Compare to the full refit including weight changes.
        direct=np.einsum('pni,ni->np',u,effect[s])
        early=gg['kind']=='APO/r'
        rec.append(dict(Tearly=direct[early].sum(0),Tlate=direct[~early].sum(0),sid=data['sid'][lo],Te=pm[0],Tn=pm[1],Tse=se,Tsn=sn,
                        Tchanged=int(changed[s].sum()),Tvisits=hi-lo,
                        **{'T'+x:e[x] for x in ('cov','draw','components','support')}))
    return pd.DataFrame(rec)


def part(name):
    from .stellar_field_v217 import lookup
    path=TMP/(name+'.parquet')
    note=path.with_suffix('.json')
    if note.is_file():
        assert read_summary(note)==dict(sign=SIGN,sha=digest(path))
        return
    rows=[]
    for k,g in F.iloc[SETS[name]].groupby('component'):
        g=g.sort_values(['sid','observation_time']).reset_index(drop=True)
        new=transported(g,k,lookup)
        if CONTROL is None:
            base=old.evalpart(g,k)
        else:
            # sid is local to a stage. Verify its physical identity independently.
            ids=g.drop_duplicates('sid').set_index('sid').physical_id
            base=CONTROL.reindex(ids.index)
            if not base.physical_id.eq(ids).all():raise ValueError('J/L identity mismatch')
            base=base.reset_index()
        if len(base)!=len(new):raise ValueError('Changed fit population')
        if not len(base):continue
        joined=base.merge(new,on='sid',validate='1:1')
        if len(joined)!=len(base):raise ValueError('Missing paired T fit')
        rows.append(joined)
    write_table(pd.concat(rows,ignore_index=True),path)
    save_json(note,dict(sign=SIGN,sha=digest(path)))


def targets(stage,src,net,sign):
    global CONTROL
    old.GR=pd.read_parquet(net,use_threads=False)
    f=pd.read_parquet(src,filters=[('sample','in',LABELS)],use_threads=False)
    assert f.detection_id.is_unique and old.GR.index.is_unique
    f['strict']=old.matched(f,old.GR,'conn')
    f['triplet']=old.matched(f,old.GR,'common')&f.strict if 'common' in old.GR else False
    CONTROL=None
    if stage=='fresh':
        f['unseen']=unseen(f)
        flow={}
        for name,g in f.groupby('sample'):
            a=g[g.unseen]
            flow[name]=dict(all=old.profile(g),fresh=old.profile(a),JL=old.profile(a[a.strict]))
        t=f[f.strict&f.unseen].reset_index(drop=True)
    else:
        pri=old.D/f'private_{stage}_fit.parquet'
        assert sign['control']==digest(pri)
        receipt=read_summary(old.D/f'flow_{stage}.json')
        assert receipt['signature'][:2]==[sign['source'],sign['net']]
        flow=receipt['flow']
        CONTROL=pd.read_parquet(pri,use_threads=False).set_index('sid',verify_integrity=True)
        t=f[f.sid.isin(CONTROL.index)].reset_index(drop=True)
        assert t.strict.all() and t.sid.nunique()==len(CONTROL)
        assert members(t)==receipt['signature'][2], 'Frozen member digest mismatch'
    sign['members']=members(t)
    assert len(t) and t.sid.notna().all() and t.component.notna().all()
    assert t.groupby('sid')[['origin','component','physical_id']].nunique().eq(1).all().all()
    return t,flow


def fit(stage):
    from . import stellar_field_v217 as field
    global F,SETS,TMP,SIGN
    fresh=stage=='fresh'
    src={'dev':old.O/'expanded','new':old.OUT,'fresh':D/'fresh'}[stage]/'private_join.parquet'
    root=D if fresh else old.D
    net=root/f'private_{stage}_net.parquet'
    meta=read_summary(root/f'{stage}_net.json')
    sign=dict(stage=stage,base=old.BASE,source=digest(src),net=digest(net),field=digest(D/'field.json'),
              training=digest(old.D/'training.json'),code=[digest(Path(x.__file__)) for x in
              (field,old,old.var,old.ker,sys.modules[__name__])])
    assert sign['source']==meta['source'] and sign['net']==meta['sha']
    model=read_summary(D/'field.json')
    assert model['base']==old.BASE and model['sources'][STAGES.index(stage)]==sign['source']
    if not fresh:
        sign['control']=read_summary(old.D/f'{stage}_fit.json')['sha']
        sign['flow']=digest(old.D/f'flow_{stage}.json')
    path=D/f'private_{stage}_fit.parquet'
    note=D/f'{stage}_fit.json'
    if note.is_file():
        receipt=read_summary(note)
        if all(receipt['inputs'].get(key)==v for key,v in sign.items()):
            assert digest(path)==receipt['sha']
            print('reuse',stage,receipt['tracks'],flush=True)
            return
    old.DEV=False
    old.MODES='JL'
    old.MODEL=read_summary(old.D/'training.json')
    F,flow=targets(stage,src,net,sign)
    SIGN=hashlib.sha256(repr(sign).encode()).hexdigest()
    print('lock',stage,SIGN,len(F),F.sid.nunique(),flush=True)
    TMP=D/('tracks-'+stage+'-'+SIGN[:12])
    TMP.mkdir(exist_ok=True)
    for k in sorted(F.component.unique()):field.prepare_lookup(k)
    SETS={}
    sid=F.sid.to_numpy()
    for name,i in F.groupby('origin').indices.items():
        ns=max(1,int(np.ceil(len(i)/18000)))
        for q,x in enumerate(pd.Series(sid[i]).groupby(sid[i]%ns).indices.values()):
            SETS[name+'_'+str(q)]=i[x]
    workers=max(1,min(36,len(SETS),int(os.environ['SLURM_CPUS_PER_TASK'])//2-6))
    with old.ProcessPoolExecutor(workers,mp_context=old.get_context('fork')) as pool:
        for i,_ in enumerate(pool.map(part,sorted(SETS,key=lambda n:-len(SETS[n])))):
            if i%25==0:print('track',stage,i,len(SETS),flush=True)
    df=pd.concat([pd.read_parquet(TMP/(n+'.parquet'),use_threads=False)
                  for n in sorted(SETS)],ignore_index=True)
    assert df.sid.is_unique and df.physical_id.is_unique and df.jerr.max()<1e-4
    assert df.Tvisits.sum()==len(F) and len(df)==F.sid.nunique()
    if not np.isfinite(df[['Te','Tn','Tse','Tsn']].to_numpy()).all():
        raise ValueError('Invalid T result')
    write_table(df,path)
    out=dict(signature=SIGN,inputs=sign,sha=digest(path),tracks=len(df),visits=len(F),
             changed=int(df.Tchanged.gt(0).sum()),shifted_visits=df.Tchanged.sum(),flow=flow,
             max_rel=df.jerr.max(),overlap=overlap(df[df['sample']!='cluster']))
    save_json(note,old.clean(out))
    print('fitted',stage,len(df),flush=True)


def readout(stage):
    path=D/f'private_{stage}_fit.parquet'
    source=digest(path)
    assert read_summary(D/f'{stage}_fit.json')['sha']==source
    codes=[digest(Path(x.__file__)) for x in (scores,scores.metrics,scores.spatial,cluster)]
    note=D/f'summary_{stage}.json'
    if note.is_file():
        rec=read_summary(note)
        if rec['source']==source and rec['code']==codes and all(digest(D/k)==h for k,h in rec['products'].items()):
            return
    df=pd.read_parquet(path,use_threads=False)
    result,spatial=scores.run(df[df['sample']!='cluster'],stage)
    out={f'metrics_{stage}.json':result,f'spatial_{stage}.json':spatial}
    if stage=='new':
        group=pd.read_parquet(old.OUT/'private_cluster.parquet',use_threads=False)
        out['cluster.json']=cluster.run(df,group,modes='JLT')
    for name,data in out.items():save_json(D/name,old.clean(data))
    save_json(note,dict(source=source,code=codes,products={name:digest(D/name) for name in out}))
    print('scored',stage,flush=True)


def run(stages=STAGES):
    assert os.getenv('SLURM_JOB_ID') and digest(old.B/'v2.12/release.json')==old.BASE
    old.ker.ND=48
    old.prod.setup(old.B)
    old.RA0,old.RA1,old.DEC0,old.DEC1=({n:a['spec'][ax][i] for n,a in old.prod.REG.items()}
                                      for ax in ['ra','dec'] for i in [0,1])
    os.environ.setdefault('DPM_THREADS','3')
    # Isolate large visit/score heaps; production context inherited copy-on-write.
    jobs=[]
    for stage in stages:
        if stage not in STAGES:raise ValueError(stage)
        p=old.get_context('fork').Process(target=fit,args=(stage,))
        p.start()
        p.join()
        if p.exitcode:raise RuntimeError(f'{stage} fit failed ({p.exitcode})')
        for fn in (readout,diagnose):
            q=old.get_context('fork').Process(target=fn,args=(stage,))
            q.start()
            jobs.append((stage,fn.__name__,q))
    for _,_,job in jobs:job.join()
    bad=[(s,f,j.exitcode) for s,f,j in jobs if j.exitcode]
    if bad:raise RuntimeError(bad)


def diagnose(stage):
    from .stellar_check_v217 import run as check
    check(stage)
    print('matched',stage,flush=True)


if __name__=='__main__':run(sys.argv[1:] or STAGES)
