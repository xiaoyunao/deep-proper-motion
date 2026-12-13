"""One lock and one independent test. The v2.10 experiment stays historical."""
import os
from pathlib import Path
import numpy as np
import pandas as pd
from .io import digest,read_summary,save_json
from . import closure_pilot_v210 as pilot
from .closure_scope_v210 import locate,read_scope
from .closure_decision_v210 import details
from .chromatic_endpoints_v29 import endpoint,delta
from .chromatic_pilot_v29 import pm_summary
from .chromatic_visits_v29 import key
from .chromatic_model_v29 import design
from .production_targets_v27 import context
from .final_model_v211 import CORE,KINDS,colour,checked

def audit(row,g,ii,H,j,xy,t,c,center,variants,grad,state):
    k=int(g.component.iloc[0])
    pieces=PIECES[k][g.gi0.to_numpy()]
    ref=-np.einsum('pni,nki->kp',H,pieces)
    row['piece']=ref.ravel()
    row['direct']=-np.einsum('pni,nij,njk->kp',H,j,TERMS[ii]).ravel()
    row['ra'],row['dec']=state['position_deg']
    u=g.kind.eq('DECam/u').to_numpy()
    row['u']=int(u.sum())
    if u.any():
        lever=np.linalg.norm(H,axis=(0,2))
        row['lever']=lever[u].sum()/lever.sum()
        if len(np.unique(t[~u]))>1:
            r=pilot.fit_vector_motion(xy[~u],t[~u],c[~u],2015.5)
            row['ue'],row['un']=pilot.icrs_motion(*r.coeff,center,r.cov)['pm_icrs_masyr']

def tab(z):
    return dict(n=len(z),p16_50_84=np.percentile(z,[16,50,84],axis=0))

def decomposition(f,p,model):
    pos=[]
    for idx,(kind,t) in enumerate(model['terms']):
        x=TERMS[:,:,idx]
        use=f.kind.eq(kind).to_numpy() & f.supported.to_numpy()
        pos.append(dict(kind=kind,term=t,position=tab(x[use])))
    by=[]
    for lo,g in p.groupby(np.floor(p.refmag)):
        if lo not in (21,22,23):continue
        direct=np.stack(g.direct).reshape(len(g),-1,2)
        ref=np.stack(g.piece).reshape(len(g),-1,2)
        np.testing.assert_allclose(ref.sum(1),g[['frame_e','frame_n']],atol=1e-6)
        np.testing.assert_allclose(ref.sum(1)+direct.sum(1),g[['combined_pred_e','combined_pred_n']],atol=1e-6)
        baseline=g[['basee','basen']].to_numpy()
        out=dict(mag=lo,n=len(g),base=pm_summary(baseline),reference_only=pm_summary(baseline+ref.sum(1)),
            reference={k:tab(ref[:,j]) for j,k in enumerate(CORE)},
            core=pm_summary(g[['coree','coren']].to_numpy()),combined=pm_summary(g[['combinede','combinedn']].to_numpy()),
            pm=[tab(direct[:,j]) for j in range(direct.shape[1])])
        u=g[g.u>0]
        if len(u):
            keep=u.dropna(subset=['ue','un'])
            out['u']=dict(n=len(u),visits=int(u.u.sum()),lost=len(u)-len(keep),leverage=tab(u.lever),
              before=pm_summary(keep[['basee','basen']].to_numpy()),after=pm_summary(keep[['ue','un']].to_numpy())) if len(keep) else dict(n=len(u),lost=len(u))
        by.append(out)
    return dict(direct=pos,by_mag=by)

def stars(b,res):
    tables=[]
    for name in ['HLC','GPS1+']:
        f=res[res['sample'].eq(name)]
        a=pd.read_parquet(b/'v2.9/adopted/v2.8/adoption/science'/('private_'+name+'.parquet'))
        a=a.loc[a.matched,['ground_id','dm_e','dm_n','adopted_e','adopted_n']].rename(columns={'ground_id':'physical_id'})
        f=f.merge(a,on='physical_id',validate='one_to_one')
        assert np.max(np.hypot(f.adopted_e-f.basee,f.adopted_n-f.basen))<1e-4
        f=f[f.refmag.between(21,23.5,inclusive='left')]
        for tag,g in f.groupby(f.physical_id.map(lambda x:key(x)%2)):
            raw=g[['dm_e','dm_n']].to_numpy()
            factors={k:pm_summary(raw+g[[k+'e',k+'n']].to_numpy()-g[['basee','basen']].to_numpy()) for k in ['core','combined']}
            tables.append(dict(name=name,fold=int(tag),support=int(g.ok.sum()),base=pm_summary(raw),**factors))
    return tables

def lock(b,w,models,meta):
    global PIECES,TERMS
    p=b/'v2.9/private_pilot.parquet'
    assert digest(p)==read_summary(b/'v2.9/pilot.json')['sha']
    f=pd.read_parquet(p,filters=[('role','in',['dev','transfer'])])
    import duckdb
    with duckdb.connect(str(b/'v2.9/adopted/v2.8/adoption/amendments.duckdb'),read_only=True) as db:
        previous=db.sql('SELECT previous_id FROM aliases').fetchnumpy()['previous_id']
    a=colour(f[~f.physical_id.isin(previous)].copy()).reset_index(drop=True)
    print('dev roles',a['sample'].value_counts(),flush=True)
    PIECES={i:np.load(w/f'private_response_{i}.npz')['pieces'] for i in range(4)}
    variants={k:read_summary(w/(n+'.json')) for k,n in [('core','core'),('combined','joint')]}
    fit=variants['combined']
    TERMS=design(a,fit['terms'])*np.asarray(fit['coefficient'])
    res=pilot.evaluate(a,models,variants,56,audit=audit)
    assert res.discrepancy.max()<1.e-4
    res['zone']=locate(res.ra.to_numpy(),res.dec.to_numpy(),*read_scope(b))
    res=res[res.zone==3]
    q=res[res['sample']=='QSO']
    dist=decomposition(a,q,fit)
    scores={k:pilot.score(q,k) for k in ['base','core','combined']}
    st=stars(b,res)
    transfer=[r for r in st if not r['fold']]
    ok=len(transfer)==2 and all(r['combined']['p68']<r['core']['p68'] and
          np.all(r['combined']['nmad']<=r['core']['nmad']) for r in transfer)
    choice='combined' if scores['core']-scores['combined']>.05 and ok else 'core'
    print('lock',choice,scores,flush=True)
    save_json(w/'selection.json',dict(scores=scores,transfer_pass=ok,choice=choice,stars=st,diagnostics=dist,
       development=len(q),models=digest(w/'models.json'),protocol=meta['protocol'],code=digest(Path(__file__))))
    TERMS=PIECES=None

def run(b):
    w=b/'v2.11'
    checked(b)
    _,models,h,_=context(b)
    meta=read_summary(w/'models.json')
    assert meta['reference']==h and meta['protocol']==digest(Path('docs/protocol_v211.md'))
    for k,sha in meta['files'].items():assert digest(w/(k+'.json'))==sha
    pilot.RESPONSE=pilot.frames(w)
    if not (w/'selection.json').exists():lock(b,w,models,meta)
    sel=read_summary(w/'selection.json')
    assert sel['models']==digest(w/'models.json')
    choice=sel['choice']
    fit=read_summary(w/('joint.json' if choice=='combined' else 'core.json'))
    path=w/'private_confirm.parquet'
    assert digest(path)==read_summary(w/'confirmation.json')['sha']
    data=colour(pd.read_parquet(path))
    assert data.role.eq('fresh').all()
    receipt=w/'paired.json'
    if not receipt.exists():
        print('Confirm',len(data),flush=True)
        r=pilot.evaluate(data,models,{choice:fit},56,True)
        assert r.discrepancy.max()<1e-4 and r.physical_id.is_unique
        # Exact release mask via owner-resolved, signed geography.
        from .final_pairs_v211 import lookup
        s=lookup(b,r.physical_id)
        r=r.merge(s[['physical_id','zone','early','late','mode']],on='physical_id',validate='one_to_one',how='left')
        assert (r.early & r.late & r['mode'].str.startswith('joint')).all()
        r.to_parquet(w/'private_result.parquet',index=False)
        data[['physical_id','detection_id','supported','kind','p11','p12','p22','dc','dm','db']].to_parquet(w/'private_applicability.parquet',index=False)
        save_json(receipt,dict(selection=digest(w/'selection.json'),sha=digest(w/'private_result.parquet'),
           n=len(r),diff=r.discrepancy.max(),statuses=digest(w/'private_applicability.parquet')))
    assert read_summary(receipt)['selection']==digest(w/'selection.json')
    assert digest(w/'private_result.parquet')==read_summary(receipt)['sha']
    r=pd.read_parquet(w/'private_result.parquet')
    q=r[(r.zone==3)&r.refmag.ge(21)&r.refmag.lt(23.5)].reset_index(drop=True)
    if not (w/'endpoint.json').exists():
        d=endpoint(q,choice,48)
        d.pop('passed')
        assert 'upper' in d
        raw=[]
        for lo in [21,22]:
            g=q[np.floor(q.refmag)==lo]
            raw.extend(delta(g[['basee','basen']].to_numpy(),g[[choice+'e',choice+'n']].to_numpy(),np.ones(len(g))))
        d.update(point=raw,bias=bool(d['upper'][0]<0),protection=bool(np.all(np.array(raw)<=np.tile([.10,.10,.05,.05,.05,.002],2))),
          choice=choice,paired=digest(receipt),selection=digest(w/'selection.json'),
          strata_details={k:dict(n=len(g),field=[pilot.score(g,c) for c in ['base',choice]],rows=details(g,choice)) for k,g in
            [('all',q),('supported',q[q.ok]),('unsupported',q[~q.ok]),('reserved_sky',q[q.test_sky]),('reserved_time',q[q.test_group]),('both',q[q.test_group & q.test_sky])]},
          linear_error=tab(q[choice+'_linear_error']))
        print('PM',d['field'],raw,flush=True)
        save_json(w/'endpoint.json',d)
    from .final_geometry_v211 import diagnostic
    diagnostic(b,models,fit,data[data.physical_id.isin(q.physical_id)],pilot.RESPONSE)

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
