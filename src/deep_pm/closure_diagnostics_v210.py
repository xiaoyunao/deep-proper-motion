"""Group-centred transfer and paired sky-bias diagnostics."""
import os
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import pandas as pd
import numpy as np
from .chromatic_model_v29 import design
from .chromatic_decision_v29 import trends,redshift
from . import chromatic_conditions_v29 as conditions
from .closure_model_v210 import transform
from .closure_pilot_v210 import frames
from .production_targets_v27 import context
from .io import save_json,read_summary,digest

def positions(f,fit,models,frames,design=design):
    from .coordinate_metric import forward_jacobian
    f=f.loc[f.supported].copy()
    f['tan']=np.hypot(f.ze,f.zn)
    f=f.loc[(f.tan>1.e-6)].reset_index(drop=True)
    y=f[['east','north']].to_numpy()
    delta=np.zeros_like(y)
    for i in range(0,len(f),50000):
        sl=slice(i,i+50000)
        delta[sl]=design(f.iloc[sl],fit['terms'])@fit['coefficient']
    base=np.zeros_like(y)
    for k,i in f.groupby('component').indices.items():
        ix=f.gi0.to_numpy()[i]
        j=forward_jacobian(f.ra_deg.to_numpy()[i],f.dec_deg.to_numpy()[i],models[k][0])
        delta[i]+=np.linalg.solve(j,frames[k][0][ix,:,None])[:,:,0]
        base[i]=np.linalg.solve(j,models[k][2][ix,:,None])[:,:,0]
    f['prediction_e'],f['prediction_n']=delta.T
    # Stellar external positions and stationary-source cross-night references
    # have different meanings. No stellar PM constraint enters the PM fit.
    absolute=f['sample'].eq('DR3').to_numpy()
    f['independent']=absolute | f.groupby('physical_id').night.transform('nunique').gt(1)
    for tag,values in [('pre',y+base),('raw',y),('new',y-delta)]:
        z=f[['ze','zn']].to_numpy()/f.tan.to_numpy()[:,None]
        for j,axis in enumerate('en'):
            x=pd.Series(values[:,j])
            tot=x.groupby(f.physical_id)
            within=x.groupby([f.physical_id,f.night])
            denom=tot.transform('size')-within.transform('size')
            center=(tot.transform('sum')-within.transform('sum'))/denom.where(denom>0)
            f[tag+axis]=np.where(absolute,x,x-center)
        f[tag+'par']=f[tag+'e']*z[:,0]+f[tag+'n']*z[:,1]
        f[tag+'perp']=f[tag+'n']*z[:,0]-f[tag+'e']*z[:,1]
    f['predictor']=f.tan*f.dc
    return f.loc[f.independent]


def run(b):
    w=b/'v2.10'
    old=b/'v2.9'
    _,models,h,_=context(b)
    ff=frames(w)
    meta=read_summary(w/'models.json')
    assert meta['base']==h
    sel=read_summary(w/'selection.json')
    trial=read_summary(w/(sel['choice']+'.json'))
    assert digest(w/(sel['choice']+'.json'))==meta['files'][sel['choice']]
    gal=read_summary(w/'galaxy.json')
    gf=dict(terms=[[k,'dcr'] for k in gal['kinds']],coefficient=gal['coefficient'])
    cols=['physical_id','role','sample','kind','group','night','r','cell','Z','dc','dm','shape',
         'sec_z','tan','magnitude','magnitude_error','fwhm','predictor','ra_deg','dec_deg','observation_time',
         'prediction_e','prediction_n','pree','pren','rawe','rawn','newe','newn','rawpar','rawperp','newpar','newperp']
    tabs=[]
    for file,proof,kind in [(w/'private_confirm.parquet',w/'confirmation.json','QSO'),
                     (old/'private_dr3.parquet',old/'dr3.json','star'),
                     (old/'private_galaxies_cg.parquet',old/'galaxies_cg.json','gal')]:
        assert digest(file)==read_summary(proof)['sha']
        a=pd.read_parquet(file)
        if kind=='gal':
            a=a.loc[a.is_holdout].copy()
        else:
            a=transform(a,meta['law'])
            if kind=='QSO':
                a['Z']=a.physical_id.map(redshift(b,a))
        data=positions(a,gf if kind=='gal' else trial,models,ff)
        print('positions',kind,len(data),flush=True)
        tabs.append(data.reindex(columns=cols))
        del a,data
    data=pd.concat(tabs,ignore_index=True)
    del tabs
    p=w/'private_positions.parquet'
    data.to_parquet(p,index=False)
    # For comparison use physical colours as measured in the proxy and
    # marginalize the other predictors with identical visits in both arms.
    table=trends(data)
    conditions.DATA=data
    keys=list(data.groupby(['role','kind']).groups)
    with ProcessPoolExecutor(max_workers=8) as pool:
        partial=[x for x in pool.map(conditions.analyse,keys) if x]
    response=np.stack([row['coefficient'][0,[0,1,4,5]] for row in table if
                       row['role']=='fresh' and row['kind'] in ('DECam/g','DECam/r')])
    rms=np.sqrt(np.mean(response**2,axis=0))
    gate=bool(len(response)==2 and rms[2]<rms[0] and rms[3]<=rms[1])
    print('geometry',rms,gate,flush=True)
    save_json(w/'diagnostics.json',dict(selection=digest(w/'selection.json'),positions=digest(p),
         partial=partial,trends=table,geometry=rms,passed=gate))

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
