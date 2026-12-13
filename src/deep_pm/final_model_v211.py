"""Restricted residual model and exact regauging on the signed v2.10 basis."""
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from .io import digest,read_summary,save_json
from .closure_model_v210 import summaries
from .chromatic_model_v29 import regress,design,calibration_draws,support
from .closure_reference_v210 import regauge,exposure_table
from .production_targets_v27 import context

CORE=('DECam/g','DECam/r','DECam/z')
KINDS=('APO/r',*CORE)
PARENT="14d940938f81b888717b01169e55dcce7c27d3e7ebf2cd12bb314c538ff1e094"
def checked(b):
    w=b/'v2.10'
    assert digest(w/'release.json')==PARENT
    rel=read_summary(w/'release.json')
    for k in ['galaxy','response','models','pairs']:
        assert digest(w/(k+'.json'))==rel['dependencies'][k]
    return rel

def colour(f):
    # Universal measurement-error rule; never infer a population label.
    s=summaries(f)
    a=f.join(s[['var_ri','var_gi','cov_ri_gi']].rename(columns=dict(var_ri='p11',var_gi='p22',cov_ri_gi='p12')),on='physical_id')
    a['supported']=a.supported & a.p22.between(0,.25) & a.p11.notna()
    a['dc']=np.where(a.survey.eq('SDSS'),a.obs_ri-.3,a.obs_gi-.7)
    mag=a.magnitude.where(a.magnitude.between(10,35)&a.magnitude_error.between(0,1))
    center=mag.groupby([a.physical_id,a.kind]).transform('median')
    a['db']=(mag-center).fillna(0).clip(-1,1)
    a['stable_band']=center-21
    return a

def core_response(point,basis,nsc,coef,deviation):
    def delta(theta):
        return regauge(point,basis@theta,nsc)-point
    shift=delta(coef)
    return shift,np.stack([delta(coef+d)-shift for d in deviation],1)

def response(b,models):
    v=b/'v2.10'
    w=b/'v2.11'
    checked(b)
    gal=read_summary(v/'galaxy.json')
    kinds=gal['kinds']
    use=np.isin(kinds,CORE)
    assert use.sum()==3
    theta=np.array(gal['coefficient'])*use
    draws=(np.array(gal['reference_shift'])+gal['noise'])*use
    exp=exposure_table(v)
    out=[]
    for c in read_summary(v/'response.json')['components']:
        k=c['component']
        m=models[k]
        p=v/f'private_response_{k}.npz'
        assert digest(p)==c['sha'] and c['ticket']['graph']==m[-1]
        nsc=np.array(m[1].str.startswith('NSC:'))
        z=np.load(p)
        band=pd.Index(kinds).get_indexer(exp.reindex(m[1]).kind)
        assert np.array_equal(z['band'],band)
        basis=z['basis']
        np.testing.assert_allclose(regauge(m[2],basis@gal['coefficient'],nsc)-m[2],z['shift'],atol=1.e-6)
        shift,sample=core_response(m[2],basis,nsc,theta,draws)
        dest=w/p.name
        # Exact additive attribution using ordered differences of the gauge.
        pieces=[]
        prev=np.zeros_like(shift)
        for name in CORE:
            ix=kinds.index(name)
            active=basis[:,:,ix]*theta[ix]
            # Recenter after each increment to preserve the median convention.
            new=regauge(m[2]+prev,active,nsc)-m[2]
            pieces.append(new-prev)
            prev=new
        np.testing.assert_allclose(prev,shift,atol=1.e-6)
        np.savez(dest,shift=shift,draws=sample,pieces=np.stack(pieces,1))
        out.append(dict(component=k,graph=m[-1],basis=c['sha'],sha=digest(dest),
           groups=len(shift),shift_p50_p95=np.percentile(np.linalg.norm(shift,axis=1),[50,95]),
           bands={name:int(sum(band==i)) for i,name in enumerate(kinds)}))
        print('response',k,flush=True)
    save_json(w/'response.json',dict(components=out,kinds=kinds,coefficient=theta,reference=read_summary(v/'response.json')['reference'],
        source=digest(v/'galaxy.json'),draw_cov=np.cov(draws,rowvar=False)))

def train(label):
    f,dev,models,w=DATA
    name='fixed' if label=='core' else 'combined'
    if label=='band':
        f=f.assign(dm=f.stable_band,supported=f.supported & f.stable_band.notna())
    result,aux=regress(f,KINDS,name)
    ref,noise=calibration_draws(*aux,models)
    priors=np.array([{'DECam/g':40,'DECam/r':20,'DECam/z':6}[k] if t=='dcr' else 5 for k,t in result['terms']])
    v=result['cov']
    pull=priors**2/(priors**2+np.diag(v))
    coeff=pull*result['coefficient']
    result.update(undamped=result['coefficient'],coefficient=coeff,pull=pull,reference_shift=ref*pull,noise=noise*pull,
        shrunk_covariance=pull[:,None]*v*pull[None,:],paired_cov=np.cov((ref+noise)*pull,rowvar=False))
    scores=[]
    for hold,t in dev.groupby('test_group'):
        t=t[t.supported & t.kind.isin(KINDS) & t.stable_band.notna()].copy()
        if label=='band':t['dm']=t.stable_band
        diff=t[['east','north']].to_numpy()-design(t,result['terms'])@coeff
        for col in [t.physical_id,t.group,t.physical_id]:
            diff-=pd.DataFrame(diff).groupby(col.to_numpy()).transform('mean').to_numpy()
        scores.append(dict(held=bool(hold),n=len(t),residual=np.percentile(np.linalg.norm(diff,axis=1),[50,68,95])))
    result['dev']=scores
    result['condition']=float(np.sqrt(result['singular'][0]/result['singular'][-1]))
    save_json(w/(label+'.json'),result)
    print(label,scores,result['condition'],flush=True)
    return digest(w/(label+'.json'))

def run(b):
    global DATA
    w=b/'v2.11'
    _,models,h,_=context(b)
    assert h==checked(b)['reference']
    response(b,models)
    p=b/'v2.9/private_pilot.parquet'
    assert digest(p)==read_summary(b/'v2.9/pilot.json')['sha']
    f=pd.read_parquet(p,filters=[('role','in',['train','dev'])])
    tr=colour(f[f.role.eq('train') & ~f.night_test & ~f.cell_test].copy())
    dev=colour(f[f.role.eq('dev')].copy())
    del f
    DATA=tr,dev,models,w
    names=['core','joint','band']
    with ProcessPoolExecutor(max_workers=3) as pool:
        files=dict(zip(names,pool.map(train,names)))
    save_json(w/'models.json',dict(files=files,reference=h,protocol=digest(Path('docs/protocol_v211.md')),
            response=digest(w/'response.json'),support=support(tr).reset_index().to_dict('records')))
if __name__=='__main__':
    assert os.environ.get('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
