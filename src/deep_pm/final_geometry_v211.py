"""Locked core geometry, held references, QSO redshift, and stellar checks."""
import numpy as np
import pandas as pd
from .closure_diagnostics_v210 import positions,trends,redshift
from .closure_check_v210 import sandwich
from .final_model_v211 import CORE,colour
from .io import read_summary,save_json,digest

def quality(g):
    z=g[['rawe','rawn','newe','newn']].to_numpy()
    m=np.median(z,axis=0)
    return dict(n=len(g),median=m,nmad=1.4826*np.median(abs(z-m),axis=0),
         median_abs_zenith=np.median(abs(g[['rawpar','newpar']].to_numpy()),axis=0))

def diagnostic(b,models,fit,data,frames):
    w=b/'v2.11'
    old=b/'v2.9'
    gal=read_summary(w/'response.json')
    gf=dict(terms=[[k,'dcr'] for k in gal['kinds']],coefficient=gal['coefficient'])
    tabs=[]
    data=data.copy()
    data['Z']=data.physical_id.map(redshift(b,data))
    tabs.append(positions(data,fit,models,frames))
    extra=[]
    for file,proof,kind in [('private_dr3.parquet','dr3.json','star'),('private_galaxies_cg.parquet','galaxies_cg.json','gal')]:
        path=old/file
        assert digest(path)==read_summary(old/proof)['sha']
        a=pd.read_parquet(path)
        if kind=='gal':
            a=a[a.is_holdout].copy()
            only=positions(a,dict(terms=gf['terms'],coefficient=np.zeros(len(gf['terms']))),models,frames)
            extra=[dict(kind=k,**quality(g)) for k,g in only.groupby('kind')]
        else:
            a=colour(a)
        tabs.append(positions(a,gf if kind=='gal' else fit,models,frames))
    cols=['physical_id','role','sample','kind','group','night','r','cell','Z','dc','dm','shape',
          'sec_z','tan','magnitude','magnitude_error','fwhm','predictor','ra_deg','dec_deg','observation_time',
          'prediction_e','prediction_n','pree','pren','rawe','rawn','newe','newn','rawpar','rawperp','newpar','newperp']
    f=pd.concat([a.reindex(columns=cols) for a in tabs],ignore_index=True)
    p=w/'private_positions.parquet'
    f.to_parquet(p,index=False)
    check=sandwich(f,CORE)
    q=check['point']
    print('core geometry',check,flush=True)
    results=trends(f)
    sub=[]
    for (role,k),g in f.groupby(['role','kind']):
        if k not in CORE:continue
        for name,key in [('redshift',pd.cut(g.Z,[0,1,2,3,9])),('seeing',pd.cut(g.fwhm,[0,1,1.5,3,10])),
                        ('mag_error',pd.cut(g.magnitude_error,[0,.05,.15,.3,1]))]:
            for value,t in g.groupby(key,observed=True):
                if len(t)>=100:sub.append(dict(role=role,kind=k,variable=name,level=str(value),**quality(t)))
    d=read_summary(w/'endpoint.json')
    passed=bool(d['bias'] and d['protection'] and q[2]<=.8*q[0] and q[3]-q[1]<=.5)
    save_json(w/'decision.json',dict(accepted=passed,choice=d['choice'] if passed else 'C0',test=d['choice'],
      endpoint=digest(w/'endpoint.json'),positions=digest(p),geometry=check,by_group=sub,
      holdout_ref_only=extra,trends=results,classes=[dict(role=r,kind=k,**quality(g)) for (r,k),g in f.groupby(['role','kind'])]))
    print('adopt',passed,flush=True)
