"""Full C0 response with the production gauge, exact group graph and native weights."""
import os
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.time import Time
from numba import set_num_threads
from .color_design_v26 import ALIASES,SITES,zenith_vectors
from .chromatic_model_v29 import regress,calibration_draws
from .coordinate_metric import forward_jacobian,sky_basis
from .full_reference_solver import fit_component,SchurProblem
from .closure_schur_v210 import response,regauge,shifts
from .production_targets_v27 import context
from .io import save_json,digest,read_summary
from .zero_point import read_checkpoint

def exposure_table(w):
    p=w/'active/times.parquet'
    assert digest(p)==read_summary(p.with_suffix('.json').with_name('exposures.json'))['sha']
    f=pd.read_parquet(p)
    f=f.loc[(f.dt<1.e-6)&(f.n==1)].copy()
    f['site']=f.instrument.str.lower().map(ALIASES)
    f['kind']=f.site+'/'+f.band
    f[["zx","zy","zz"]]=np.nan
    for site,i in f.groupby('site').groups.items():
        t=Time(f.loc[i,'tt'].to_numpy(),format='mjd',scale='tt').utc.mjd
        f.loc[i,['zx','zy','zz']]=zenith_vectors(t,SITES[site])
    return f.set_index('group')

def galaxy(b,models):
    p=b/'v2.9/private_galaxies_cg.parquet'
    old=read_summary(b/'v2.9/galaxies_cg.json')
    assert digest(p)==old['sha']
    f=pd.read_parquet(p)
    kinds=[t[0] for t in old['within_band']['terms'] if t[0]!='APO/r']
    f=f.loc[~f.is_holdout & ~f.night_test & ~f.cell_test]
    result,raw=regress(f,kinds,'dcr',within_band=True)
    shift,noise=calibration_draws(*raw,models)
    prior=np.array([dict(g=40,r=20,i=10,z=6,Y=5,u=15,VR=20)[k.split('/')[1]] for k in kinds])
    var=np.diag(result['cov'])
    pull=prior**2/(prior**2+var)
    coef=pull*np.asarray(result['coefficient'])
    save_json(b/'v2.10/galaxy.json',dict(kinds=kinds,estimate=result,coefficient=coef,
            prior=prior,pull=pull,cov=pull[:,None]*result['cov']*pull[None,:],
            reference_shift=shift*pull,noise=noise*pull))
    return kinds,coef,(shift+noise)*pull

def component(b,k,context_model,c,gmeta,exp):
    w=b/'v2.10'
    path=b/c['folder']
    phot=w/'active'/str(k)/'sources.parquet'
    center,index,point,_,_,sha=context_model
    ticket=dict(graph=sha,galaxy=digest(w/'galaxy.json'),sources=digest(phot),
                exposures=digest(w/'active/times.parquet'),code=digest(Path(__file__)),
                schur=digest(Path(__file__).with_name('closure_schur_v210.py')))
    assert ticket['sources']==read_summary(phot.with_suffix('.json'))['sha']
    dest=w/f'private_response_{k}.npz'
    record=w/f'response_{k}.json'
    if record.exists() and read_summary(record)['ticket']==ticket and digest(dest)==read_summary(record)['sha']:
        return read_summary(record)
    set_num_threads(2 if k else 64)
    binding=read_summary(path/'private_numeric_binding.json')
    for name,h in binding['files'].items():
        if digest(path/name)!=h:raise ValueError('Changed reference arrays')
    ptr,g,prec,y,names=[np.load(path/(key+'.npy'),mmap_mode='r') for key in ['ptr','groups','precision','values','names']]
    assert (names==index.to_numpy()).all()
    ck=read_checkpoint(path/'checkpoints/robust.npz')
    nsc=np.asarray([str(n).startswith('NSC:') for n in names])
    np.testing.assert_allclose(regauge(ck['point'],0,nsc),point,atol=1.e-7)
    t=pd.read_parquet(phot)
    assert t.rid.is_unique
    col=np.full(len(ptr)-1,np.nan)
    ra=np.zeros_like(col)
    dec=ra.copy()
    ix=t.rid.to_numpy(int)
    col[ix]=t.gi
    ra[ix]=t.ra
    dec[ix]=t.dec
    kinds,coef,dr=gmeta
    v=exp.reindex(index)
    band=pd.Index(kinds).get_indexer(v.kind)
    zen=v[['zx','zy','zz']].fillna(0.).to_numpy()
    print('graph',k,'colours',np.isfinite(col).sum(),'mapped',sum(band>=0),'of',sum(nsc),flush=True)
    if k==0 and (np.isfinite(col).sum()<len(col)/2 or sum(band>=0)<sum(nsc)*.95):
        raise ValueError('Insufficient reference metadata')
    sky=np.empty((len(col),3,3))
    jac=np.empty((len(col),2,2))
    ra[~np.isfinite(col)]=center[0]
    dec[~np.isfinite(col)]=center[1]
    for i in range(0,len(col),500000):
        a=slice(i,i+500000)
        sky[a]=sky_basis(ra[a],dec[a])
        jac[a]=forward_jacobian(ra[a],dec[a],center)
    delta=shifts(ptr,g,sky,jac,zen,col)
    del sky,jac,t
    (basis,error),parity=response(ptr,g,prec,ck['weight'],delta,band,len(kinds))
    def change(theta):
        return regauge(ck['point'],basis@theta,nsc)-point
    shift=change(coef)
    draws=np.stack([change(coef+d)-shift for d in dr],axis=1)
    check={}
    if k:
        corrected=y-delta*np.where(band[g]>=0,coef[band[g]],0)[:,None]
        frozen=SchurProblem(ptr,g,prec,corrected,ck['weight'],len(index)).solve()[0]
        difference=regauge(frozen,0,nsc)-point-shift
        fresh=fit_component(ptr,g,prec,corrected,names,draws=1)[0]
        check=dict(frozen_max=float(abs(difference).max()),irls_p50_p95_max=np.percentile(
                   np.linalg.norm(fresh-point-shift,axis=1),[50,95,100]))
        if check['frozen_max']>.0001:raise ValueError('Reference sign/gauge mismatch')
    np.savez(dest,shift=shift,draws=draws,basis=basis,band=band)
    note=dict(ticket=ticket,sha=digest(dest),component=k,ng=len(index),nsc=sum(nsc),mapped=sum(band>=0),
      references=len(col),colours=np.isfinite(col).sum(),visits=len(g),max_normal_residual=error.max(),
      operator_relative_difference=parity,check=check,groups={s:np.percentile(np.linalg.norm(shift[j],axis=1),[16,50,84,99])
          for s,j in [('SDSS',~nsc),('NSC',nsc)] if j.any()})
    save_json(record,note)
    return note

def run(b):
    _,models,sha,_=context(b)
    assert sha==read_summary(b/'v2.10/confirmation.json')['reference']
    meta=galaxy(b,models)
    exp=exposure_table(b/'v2.10')
    groups=read_summary(b/'v2.7/main-production/adopted_reference.json')['components']
    reports=[]
    for k in [*range(1,len(groups)),0]:
        reports.append(component(b,k,models[k],groups[k],meta,exp))
    save_json(b/'v2.10/response.json',dict(reference=sha,components=reports))
if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
