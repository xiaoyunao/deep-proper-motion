"""Training/development selection and independent C0-reproduction refits."""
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
from .sdss_colour_cov_v26 import source_colour_draws

DATA=None
FIT=None

def load_visits(root,models):
    receipt=read_summary(root/'private_visit_design.json')
    paths=[root/'visits'/(n+'.parquet') for n in receipt['origins']]
    for path in paths:
        if read_summary(path.with_suffix('.json'))['signature']!=receipt['sha']:
            raise ValueError('Mismatched visit version')
    tables=[]
    # Read each small file into Arrow before conversion to avoid thousands of pandas blocks.
    import pyarrow as pa
    import pyarrow.parquet as pq
    for p in paths:
        t=read_summary(p.with_suffix('.json'))
        if digest(p)!=t['sha']:
            raise ValueError('Member checksum')
        if t['rows']:
            tables.append(pq.read_table(p,use_threads=False))
    # Normalize optional heterogeneous CSV columns before row binding.
    needed=['physical_id','detection_id','group','origin','kind','sample','mode','role','instrument',
            'dominant_group','reference_model_sha','night','survey','band','shape','exposure_id','detector_id',
            'pm_e','pm_n','r','magnitude_error_median','maximum_group_leverage','span_years','q','refmag',
            'observation_time','sigma_east_mas','sigma_north_mas','magnitude','magnitude_error','fwhm','morphology',
            'ra_deg','dec_deg','component','gi0','ze','zn','sec_z','cx','cy','cell',
            'ri','gi','var_ri','var_gi','cov_ri_gi']
    a=pd.concat([t.select(needed).to_pandas(use_threads=False) for t in tables],ignore_index=True)
    print('visits',len(a),flush=True)
    del tables
    import duckdb
    db=duckdb.connect()
    db.execute("SET threads=16")
    lookup=root.parent/'v2.7/main-production/closure/science-readback'
    keys=read_summary(lookup/'key_partitions.json')
    candidates=a[['physical_id','origin']].drop_duplicates()
    db.register('candidates',candidates)
    db.read_parquet([str(lookup/path) for path in keys]).create_view('owners')
    live=db.sql('SELECT c.* FROM candidates c SEMI JOIN owners USING(physical_id,origin)').fetchdf()
    db.close()
    print('candidate vs final ownership',len(candidates),len(live),flush=True)
    a=a.merge(live,on=['physical_id','origin'],validate='many_to_one')
    if a.groupby('physical_id').origin.nunique().max()!=1 or a.detection_id.duplicated().any():
        raise ValueError('Physical membership conflict')
    if a.groupby('physical_id').component.nunique().max()!=1:
        raise ValueError('Mixed reference')
    a=features(offset(a,models))
    a['test_group']=a.groupby('physical_id').night_test.transform('max')
    a['test_sky']=a.groupby('physical_id').cell_test.transform('max')
    a.to_parquet(root/'private_pilot.parquet',index=False,compression='zstd')
    return a

def train_one(args):
    train,models,root=DATA
    variant,fold=args
    f=train if fold=='all' else train.loc[~train[fold+'_test']]
    path=root/('fit_'+variant+'_'+fold+'.json')
    signature=[digest(root/'pilot.json'),digest(Path(__file__)),digest(Path(__file__).with_name('chromatic_model_v29.py'))]
    if path.exists():
        prior=read_summary(path)
        if prior.get('signature')==signature:
            return (variant,fold,prior['rank'],prior['dimensions'])
    table=support(f)
    kinds=table.index[table.fit].tolist()
    result,intermediate=regress(f,kinds,variant)
    if fold=='all':
        ref,noise=calibration_draws(*intermediate,models)
        result.update(reference_shift=ref,noise=noise,paired_cov=np.cov(ref+noise,rowvar=False))
    result['signature']=signature
    save_json(path,result)
    return (variant,fold,result['rank'],result['dimensions'])

def pm_summary(z):
    m=np.median(z,axis=0)
    speed=np.linalg.norm(z,axis=1)
    return dict(n=len(z),median=m,nmad=1.4826*np.median(abs(z-m),axis=0),
                p68=np.percentile(speed,68),tail=np.mean(speed>20))

def strata(f):
    x=f.loc[f.refmag.ge(21)&f.refmag.lt(23)&f.ok].copy()
    x['stratum']=x.cell*10+2*(x.refmag>=22)+(x.obs_gi>=.7)
    return x.loc[x.groupby('stratum').cell.transform('size')>=20]

def amplitude(f,label):
    x=strata(f)
    if not len(x):
        return None
    return np.sqrt(np.mean(np.sum(x.groupby('stratum')[[label+'e',label+'n']].median().to_numpy()**2,axis=1)))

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
        for v,result in variants.items():
            sky=pred[v][ii]
            correction=(j@sky[:,:,None])[:,:,0]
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
                values=source_colour_draws(g,rng)
                d=draw[g.gi0.to_numpy()].transpose(1,0,2)
                shift=d-d.mean(0)
                shift=shift+np.einsum('nij,njp,dp->dni',j,grad[ii],np.array(result['reference_shift'])+result['noise'])
                if values is not None and info['ok']:
                    cc=(values[1]-values[0])[:,(~early).astype(int)]
                    shift+=np.einsum('nij,nj,dn->dni',j,pred['colour'][ii],cc)
                rerr=g.magnitude_error_median.iloc[0]
                if np.isfinite(rerr):
                    shift+=np.einsum('nij,nj,d->dni',j,pred['mag'][ii],rng.normal(0,rerr,48))
                h=np.einsum('ip,pnj->inj',ns['state_jacobian'][[1,3]],new.influence)
                effect=-np.einsum('pni,dni->dp',h,shift)
                vv=ns['covariance'][[1,3]][:,[1,3]]+np.cov(effect,rowvar=False)
                info['se_e'],info['se_n']=np.sqrt(np.diag(vv))
                info['cross']=vv[0,1]
                info['draw_change']=np.linalg.norm(np.std(effect,0)-np.std(effect[:24],0))
        out.append(info)
    return out

def evaluate(f,models,variants,workers,final=False):
    global FIT
    f=f.reset_index(drop=True)
    pred={}
    X=None
    for name,result in variants.items():
        X=design(f,result['terms'])
        pred[name]=X@result['coefficient']
        if final:
            for label,column in [('colour','dc'),('mag','dm')]:
                d=f.copy(deep=False)
                d[column]=f[column]+1.
                pred[label]=(design(d,result['terms'])-X)@result['coefficient']
    idx=list(f.groupby('physical_id',sort=False).indices.items())
    FIT=f,None,models,variants,pred,X if final else None,final
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows=[r for block in pool.map(refit_block,[idx[j:j+200] for j in range(0,len(idx),200)]) for r in block]
    FIT=None
    return pd.DataFrame(rows)

def run(b,workers,phase):
    global DATA
    root=b/'v2.9'
    _,models,ver,_=context(b)
    if read_summary(root/'inventory.json')['reference']!=ver:
        raise ValueError('Changed C0')
    pilot=root/'private_pilot.parquet'
    record=root/'pilot.json'
    if record.exists():
        note=read_summary(record)
        if note['sha']!=digest(pilot) or note['design']!=digest(root/'private_visit_design.json'):
            raise ValueError('Sample mismatch')
        a=pd.read_parquet(pilot)
    else:
        a=load_visits(root,models)
        tr=a.loc[a.role.eq('train')]
        table=support(tr)
        print(table,flush=True)
        save_json(record,dict(sha=digest(pilot),design=digest(root/'private_visit_design.json'),
           support=table.reset_index().replace({np.nan:None}).to_dict('records'),
           roles=a.groupby('role').physical_id.nunique().to_dict()))
    if phase=='train':
        DATA=a.loc[a.role.eq('train')],models,root
        candidates=['dcr','static','joint','space']
        tasks=[(v,g) for g in ['all','night','cell'] for v in candidates]
        with ProcessPoolExecutor(max_workers=min(3,workers)) as pool:
            for stat in pool.map(train_one,tasks):
                print(stat,flush=True)
        DATA=None
        dev=a.loc[a.role.eq('dev')]
        measures={}
        for fold,col in [('all',None),('night','test_group'),('cell','test_sky')]:
            variants={v:read_summary(root/('fit_'+v+'_'+fold+'.json')) for v in candidates}
            test=dev if col is None else dev.loc[dev[col]]
            result=evaluate(test,models,variants,workers)
            result.to_parquet(root/('private_dev_'+fold+'.parquet'),index=False)
            if result.discrepancy.max()>1.e-4:
                raise ValueError('C0 discrepancy')
            measures[fold]={v:amplitude(result,v) for v in ['base']+candidates}
            print(fold,measures[fold],flush=True)
        scores=measures['all']
        if scores['space']>scores['joint']-.05:
            candidates.remove('space')
        choice=min(candidates,key=scores.get)
        save_json(root/'selection.json',dict(sample=digest(record),choice=choice,development=measures,
                 coefficients=digest(root/('fit_'+choice+'_all.json'))))
    elif phase=='final':
        lock=read_summary(root/'selection.json')
        choice=lock['choice']
        path=root/('fit_'+choice+'_all.json')
        assert digest(path)==lock['coefficients'] and digest(record)==lock['sample']
        out=root/'private_final.parquet'
        if out.exists():
            raise ValueError('Final refit already present')
        result=evaluate(a.loc[a.role.isin(['final','transfer'])],models,{choice:read_summary(path)},workers,True)
        if result.discrepancy.max()>1.e-4:
            raise ValueError('C0 discrepancy')
        result.to_parquet(out,index=False)
        save_json(root/'paired.json',dict(selection=digest(root/'selection.json'),sha=digest(out),
             sample=result.groupby('sample').size().to_dict(),max_baseline_difference=result.discrepancy.max()))

if __name__=='__main__':
    assert os.environ.get('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion',int(sys.argv[1]),sys.argv[2])
