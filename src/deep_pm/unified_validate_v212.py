"""One signed confirmation. No selection from the outcomes."""
import os,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from . import closure_pilot_v210 as pilot
from .io import digest,read_summary,save_json
from .final_model_v211 import CORE,KINDS,colour
from .final_pairs_v211 import lookup
from .production_targets_v27 import context
from .closure_check_v210 import sandwich
from .closure_diagnostics_v210 import redshift,positions
from .chromatic_endpoints_v29 import endpoint,delta
from .chromatic_pilot_v29 import pm_summary
from .unified_model_v212 import support,candidate,design,trends,clean

def compare(g):
    out={}
    for lo,hi in [(21,22),(22,23),(23,23.5)]:
        a=g.loc[g.refmag.between(lo,hi,inclusive='left')]
        if not len(a):continue
        r={}
        for u,se in [('base','base_se_'),('trial','se_')]:
            y=a[[u+'e',u+'n']].to_numpy()
            r[u]=pm_summary(y)
            r[u]['coverage']=(abs(y)<=a[[se+'e',se+'n']].to_numpy()).mean(0)
        r.update(trends=trends(a,['base','trial']),n_direct=int(a.ok.sum()))
        out[str(lo)]=r
    return dict(n=len(g),field=[pilot.score(g,u) for u in ('base','trial')],by_mag=out)

def matched(v,f,train):
    res={}
    f=f[f.ok&f.refmag.between(21,23,inclusive='left')].copy()
    f['secz']=f.physical_id.map(v[v.kind.isin(CORE)].groupby('physical_id').sec_z.median())
    f['nlog']=np.log1p(f.visits)
    axes=['obs_gi','refmag','secz','span','nlog']
    f=f.dropna(subset=axes+['primary_instrument'])
    for k in ['night','group','cell']:
        f[k+'_seen']=f.physical_id.isin(v.loc[v[k].isin(train[k])|v[k].isna(),'physical_id'])
    a=f.loc[~f.night_seen & ~f.group_seen].copy()
    others=f.loc[f.night_seen|f.group_seen].copy()
    pairs=[]
    for k,g in a.groupby('primary_instrument'):
        o=others[others.primary_instrument.eq(k)]
        if not len(o):continue
        scale=np.array([.3,.3,.15,2.,.6])
        d,idx=cKDTree(o[axes].to_numpy()/scale).query(g[axes].to_numpy()/scale)
        take=d<1.5
        pairs.append((g[take],o.iloc[idx[take]]))
    res.update(n=len(f),no_night=int((~f.night_seen).sum()),no_group=int((~f.group_seen).sum()),
               no_cell=int((~f.cell_seen).sum()),disjoint=compare(a))
    for index,name in enumerate(['held','control']):
        if not pairs:break
        p=pd.concat([i[index] for i in pairs])
        if not len(p):continue
        y=p[['basee','basen','triale','trialn']].to_numpy()
        s=np.linalg.norm(y[:,2:],axis=1)-np.linalg.norm(y[:,:2],axis=1)
        rng=np.random.default_rng(212)
        intervals={}
        for k in ['run','night','cell']:
            code,j=pd.factorize(p[k].fillna(-1))
            group=np.bincount(code,s-s.mean())
            intervals[k]=dict(groups=len(j),change=np.percentile(s.mean()+rng.standard_normal((499,len(j)))@group/len(p),[2.5,50,97.5]))
        res[name]=dict(summary=compare(p),distinct=p.physical_id.nunique(),mean=p[axes].mean().to_dict(),radial_mean=intervals)
    return res

def lock(b,static):
    w=b/'v2.12'
    ticket=dict(design=digest(w/'private_visit_design.json'),sample=digest(w/'confirmation.json'),
        protocol=digest(Path('docs/protocol_v212.md')),development=digest(w/'development.json'),
        model=candidate(b,static),response=digest(b/'v2.11/response.json'),
        definition=digest(Path(__file__).with_name('unified_model_v212.py')))
    p=w/'lock.json'
    if p.exists():
        assert read_summary(p)==clean(ticket)
    else:save_json(p,clean(ticket))
    print('LOCKED',digest(p),flush=True)
    return ticket['model']

def run(b,static):
    w=b/'v2.12'
    trial=lock(b,static)
    _,models,sha,_=context(b)
    pilot.RESPONSE=pilot.frames(b/'v2.11')
    p=w/'private_confirm.parquet'
    assert digest(p)==read_summary(w/'confirmation.json')['sha']
    f=support(colour(pd.read_parquet(p))).reset_index(drop=True)
    path=w/'private_result.parquet'
    rec=w/'paired.json'
    if not rec.exists():
        print('visits',len(f),flush=True)
        r=pilot.evaluate(f,models,{'trial':trial},64,True,design=design)
        print('C0 max discrepancy',r.discrepancy.max(),flush=True)
        assert r.discrepancy.max()<1.e-4 and r.physical_id.is_unique
        m=lookup(b,r.physical_id)
        r=r.merge(m[['physical_id','zone','early','late','mode']],on='physical_id',validate='one_to_one',how='left')
        assert r.zone.notna().all() and ((r.early&r.late)==r['mode'].str.startswith('joint')).all()
        r.to_parquet(path,index=False)
        save_json(rec,dict(lock=digest(w/'lock.json'),sha=digest(path),n=len(r),delta=r.discrepancy.max()))
    assert read_summary(rec)['sha']==digest(path) and read_summary(rec)['lock']==digest(w/'lock.json')
    r=pd.read_parquet(path)
    q=r[r.zone.eq(3)&r.early&r.late&r.refmag.between(21,23.5,inclusive='left')].reset_index(drop=True)
    ep=w/'endpoint.json'
    if not ep.exists():
        d=endpoint(q,'trial',56)
        d.pop('passed')
        print('QSO',d.get('field'),d.get('upper'),flush=True)
        raw=[]
        for lo in [21,22]:
            a=q[np.floor(q.refmag)==lo]
            raw.extend(delta(a[['basee','basen']].to_numpy(),a[['triale','trialn']].to_numpy(),np.ones(len(a))))
        d.update(point=raw,bias=bool('upper' in d and d['upper'][0]<0),
           protection=bool(np.all(np.array(raw)<=np.tile([.10,.10,.05,.05,.05,.002],2))),
           modes={k:compare(g) for k,g in r.groupby('mode')},joint=compare(q),
           unsupported=compare(q[~q.ok]),linear_error=np.percentile(q.trial_linear_error,[50,95,99]))
        save_json(ep,clean(d))
    d=read_summary(ep)
    f['Z']=f.physical_id.map(redshift(b,f))
    a=f.copy(deep=False)
    a['supported']=a.chrom&a.geom & a.kind.ne('APO/r') | (a.kind.eq('APO/r') & a.chrom & a.geom & a.obs_ri.between(-1.,2.5))
    a['dc']=np.where(a.survey.eq('SDSS'),a.obs_ri-.3,a.dc)
    z=positions(a,trial,models,pilot.RESPONSE,design=design)
    test=sandwich(z,CORE)
    print('geometry',test,flush=True)
    z[['kind','role','group','night','physical_id','predictor','rawpar','newpar','rawperp','newperp',
        'rawe','rawn','newe','newn','dc','dm','pointlike','magok']].to_parquet(w/'private_positions.parquet')
    p=b/'v2.9/private_pilot.parquet'
    t=colour(pd.read_parquet(p,filters=[('role','=','train'),('night_test','=',False),('cell_test','=',False)]))
    t=t[t.supported&t.kind.isin(KINDS)]
    assert not f.physical_id.isin(t.physical_id).any()
    checks=matched(f,q,t)
    xy=z[['rawe','rawn','newe','newn']].to_numpy()
    out=dict(geometry=test,crossnight_p68=[np.nanpercentile(np.linalg.norm(v,axis=1),68) for v in np.hsplit(xy,2)],
             overlap=checks,endpoint=digest(ep),lock=digest(w/'lock.json'),positions=digest(w/'private_positions.parquet'))
    save_json(w/'validation.json',clean(out))

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID') and sys.argv[1] in ('D','J')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion',sys.argv[1]=='J')
