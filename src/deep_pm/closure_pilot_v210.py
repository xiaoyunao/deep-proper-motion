"""Paired C0 and coherently re-referenced robust ICRS fits."""
import os, sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import pandas as pd
import numpy as np

from .astrometry import years
from .chromatic_model_v29 import features,offset,regress,calibration_draws,design,support
from .chromatic_visits_v29 import key
from .coordinate_metric import fit_vector_motion,forward_jacobian,native_covariance
from .io import read_summary,save_json,digest
from .production_targets_v27 import context
from .standard_motion import icrs_motion
from .chromatic_pilot_v29 import strata
from .chromatic_endpoints_v29 import field
from .closure_model_v210 import transform
from .closure_scope_v210 import read_scope,locate

DATA=None
FIT=None

def refit_block(bounds):
    f,idx,models,variants,pred,grad,final=FIT
    out=[]
    for sid,ii in bounds:
        g=f.iloc[ii]
        k=int(g.component.iloc[0])
        center,_,_,draw,_,graph=models[k]
        if graph!=g.reference_model_sha.iloc[0]:
            raise ValueError('Production graph mismatch')
        xy=g[['cx','cy']].to_numpy()
        t=years(g.observation_time)
        j=forward_jacobian(g.ra_deg,g.dec_deg,center)
        c=j@native_covariance(g[['sigma_east_mas','sigma_north_mas']],50.)@j.transpose(0,2,1)
        motion=fit_vector_motion(xy,t,c,2015.5)
        state=icrs_motion(motion.coeff[0],motion.coeff[1],center,motion.cov)
        pm=state['pm_icrs_masyr']
        H=np.einsum('ip,pnj->inj',state['state_jacobian'][[1,3]],motion.influence)
        early=g.survey.eq('SDSS').to_numpy()
        lev=np.linalg.norm(H,axis=(0,2))
        nights=g.night.to_numpy()
        info={v:g[v].iloc[0] for v in ['role','sample','refmag','r','obs_ri','obs_gi','cell','test_group','test_sky','span_years','origin']}
        info.update(physical_id=sid,ok=bool(g.supported.any()),basee=pm[0],basen=pm[1],
                discrepancy=np.linalg.norm(pm-g[['pm_e','pm_n']].iloc[0].to_numpy()),
                run=nights[np.argmax(np.where(early,lev,-1))],night=nights[np.argmax(np.where(early,-1,lev))],
                supported=g.supported.sum(),visits=len(g))
        ix=g.gi0.to_numpy()
        frame,refdelta=RESPONSE[k]
        bchange=frame[ix]
        info['frame_e'],info['frame_n']=-np.einsum('pni,ni->p',H,bchange)
        info.update(ra=g.ra_deg.iloc[0],dec=g.dec_deg.iloc[0],span=g.span_years.iloc[0],
            supported_visits=int(g.supported.sum()),primary_instrument=g.instrument.iloc[np.argmax(np.where(early,-1,lev))])
        for v,result in variants.items():
            sky=pred[v][ii]
            correction=(j@sky[:,:,None])[:,:,0]
            correction+=bchange
            linear=-np.einsum('pni,ni->p',H,correction)
            if np.any(correction):
                new=fit_vector_motion(xy-correction,t,c,2015.5)
                ns=icrs_motion(new.coeff[0],new.coeff[1],center,new.cov)
            else:
                new,ns=motion,state
            delta=ns['pm_icrs_masyr']-pm
            for name,val in zip('en',ns['pm_icrs_masyr']):
                info[v+name]=val
            info[v+'_pred_e'],info[v+'_pred_n']=linear
            info[v+'_linear_error']=np.linalg.norm(delta-linear)
            if final:
                rng=np.random.default_rng(key(sid)%2**32)
                d=draw[ix].transpose(1,0,2)
                base=d-d.mean(0)
                ee=-np.einsum('pni,dni->dp',H,base)
                info['base_se_e'],info['base_se_n']=np.sqrt(state['covariance'].diagonal()[[1,3]]+ee.var(0,ddof=1))
                frame_draw=base+refdelta[ix].transpose(1,0,2)
                direct=np.einsum('nij,njp,dp->dni',j,grad[ii],np.array(result['reference_shift'])+result['noise'])
                if info['ok']:
                    aa,bb,ab=g[['p11','p22','p12']].iloc[0]
                    cc=rng.multivariate_normal([0.,0.],[[aa,ab],[ab,bb]],48)[:,(~early).astype(int)]
                    direct+=np.einsum('nij,nj,dn->dni',j,pred['colour'][ii],cc)
                rerr=g.magnitude_error_median.iloc[0]
                if np.isfinite(rerr):
                    direct+=np.einsum('nij,nj,d->dni',j,pred['mag'][ii],rng.normal(0,rerr,48))
                h=np.einsum('ip,pnj->inj',ns['state_jacobian'][[1,3]],new.influence)
                if v=='combined':
                    errors=g.magnitude_error.fillna(0).to_numpy()
                    noise=rng.normal(size=(48,len(g)))*np.where((errors>0)&(errors<1),errors,0.)
                    for ids in g.groupby('kind').indices.values():
                        noise[:,ids]-=np.median(noise[:,ids],axis=1)[:,None]
                    direct+=np.einsum('nij,nj,dn->dni',j,pred['excursion'][ii],noise)
                shift=frame_draw+direct
                dd=-np.einsum('pni,dni->dp',h,direct)
                rr=-np.einsum('pni,dni->dp',h,frame_draw)
                info['cross_e'],info['cross_n']=2*((dd-dd.mean(0))*(rr-rr.mean(0))).sum(0)/47
                effect=-np.einsum('pni,dni->dp',h,shift)
                vv=ns['covariance'][[1,3]][:,[1,3]]+np.cov(effect,rowvar=False)
                info['se_e'],info['se_n']=np.sqrt(np.diag(vv))
                info['cross']=vv[0,1]
                info['draw_change']=np.linalg.norm(np.std(effect,0)-np.std(effect[:24],0))
        if "_audit" in pred:
            pred["_audit"](info,g,ii,H,j,xy,t,c,center,variants,grad,state)
        out.append(info)
    return out

def evaluate(f,models,variants,workers,final=False,audit=None,design=design):
    global FIT
    f=f.reset_index(drop=True)
    pred={}
    X=None
    for name,result in variants.items():
        X=design(f,result['terms'])
        pred[name]=X@result['coefficient']
        if final:
            for label,column in [('colour','dc'),('mag','dm'),('excursion','db')]:
                d=f.copy(deep=False)
                d[column]=f[column]+1.
                pred[label]=(design(d,result['terms'])-X)@result['coefficient']
    if audit is not None:pred["_audit"]=audit
    idx=list(f.groupby('physical_id',sort=False).indices.items())
    FIT=f,None,models,variants,pred,X if final else None,final
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows=[r for block in pool.map(refit_block,[idx[j:j+200] for j in range(0,len(idx),200)]) for r in block]
    FIT=None
    return pd.DataFrame(rows)

def score(x,label):
    z=strata(x.reset_index(drop=True))
    if not len(z):return None
    return field(z[[label+'e',label+'n']].to_numpy(),np.ones(len(z)),
                 list(z.groupby('stratum').indices.values()))[0]

def frames(w):
    result={}
    for entry in read_summary(w/'response.json')['components']:
        k=entry['component']
        file=w/f'private_response_{k}.npz'
        assert digest(file)==entry['sha']
        with np.load(file) as d:
            result[k]=d['shift'],d['draws']
    return result

def run(b):
    global RESPONSE
    w=b/'v2.10'
    old=b/'v2.9'
    _,models,sha,_=context(b)
    fit=read_summary(w/'models.json')
    assert fit['base']==sha==read_summary(w/'response.json')['reference']
    assert digest(Path('docs/chromatic_protocol_v210.md'))==fit['protocol']
    RESPONSE=frames(w)
    variants={}
    for name,h in fit['files'].items():
        assert digest(w/(name+'.json'))==h
        variants[name]=read_summary(w/(name+'.json'))
    sig=dict(response=digest(w/'response.json'),fits=digest(w/'models.json'),code=digest(Path(__file__)))
    sel=w/'selection.json'
    if not sel.exists():
        p=old/'private_pilot.parquet'
        assert digest(p)==read_summary(old/'pilot.json')['sha']
        dev=pd.read_parquet(p,filters=[('role','=','dev')])
        data=transform(dev,fit['law'])
        print('dev',len(data),flush=True)
        res=evaluate(data,models,variants,55)
        assert res.discrepancy.max()<1.e-4
        measures={key:{v:score(x,v) for v in ['base',*variants]} for key,x in [
                 ('main',res),('night',res[res.test_group]),('cell',res[res.test_sky])]}
        choice=min(['fixed','combined'],key=measures['main'].get)
        res.to_parquet(w/'private_dev.parquet',index=False)
        print('locked',choice,measures,flush=True)
        save_json(sel,dict(ticket=sig,development=measures,choice=choice,sha=digest(w/'private_dev.parquet'),
                 max_c0=res.discrepancy.max()))
        del dev,res,data
    lock=read_summary(sel)
    assert lock['ticket']==sig
    choice=lock['choice']
    file=w/'private_confirm.parquet'
    assert digest(file)==read_summary(w/'confirmation.json')['sha']
    data=transform(pd.read_parquet(file),fit['law'])
    assert data.role.eq('fresh').all()
    print('confirm',len(data),flush=True)
    res=evaluate(data,models,{choice:variants[choice]},55,True)
    assert res.discrepancy.max()<1.e-4 and res.physical_id.is_unique
    res['zone']=locate(res.ra.to_numpy(),res.dec.to_numpy(),*read_scope(b))
    res.to_parquet(w/'private_result.parquet',index=False)
    status=data[['physical_id','detection_id','supported','kind','p11','p12','p22','dc','dm','db']]
    status.to_parquet(w/'private_applicability.parquet',index=False)
    save_json(w/'paired.json',dict(selection=digest(sel),sha=digest(w/'private_result.parquet'),
          statuses=digest(w/'private_applicability.parquet'),n=len(res),max_difference=res.discrepancy.max()))

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
