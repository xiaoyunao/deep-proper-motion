"""NGC 5466 fixed CMD sensitivity using signed weights and the full geometric mask.

Only run after v228_stars. The native sky support does not correct position-
dependent photometric losses. Never apply the old CMD area ratio to new cuts.
"""
import argparse
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

from v228_stars import (PIN,PARENT,KEY,VALUE,OUTER,read,sha,require,selection_mask,
                        observed,area,contrast,values,balance,save)
from v228_stars_check import conditional

OLD=(211.3637,28.5344)
CENTER=(211.38,28.534)
LIMITS=(.075,.210,.4,OUTER)
EXTERNAL=np.array([[.005**2, .17*.005*.004], [.17*.005*.004, .004**2]])
SEED=2285466


def samples(g,alpha,paired):
    z=g[g.common].copy() if paired else g.copy()
    z=z.reset_index(drop=True)
    on=z.on.to_numpy(bool)
    faint=z.faint.to_numpy(bool)
    grad=np.array([~faint,faint],float)
    n=grad@on
    m=grad@(~on)
    data=dict(target=n,side=m,net=n-alpha*m,noise=np.sqrt(n+alpha**2*m),
              origins=z.origin.nunique(),run=z.run.nunique(),sectors=z.stratum.nunique())
    if min(n)<5 or min(m)<5:
        return dict(data,reason='less than five in a target or side subset')
    f=dict(center=CENTER,gaia=VALUE)
    if not paired:
        z[['xE','xN']]=0.
    y=values(z,CENTER)
    def evaluate(w,boot):
        h=contrast(z,w,f)
        U=np.vstack([w,w[1]-w[0]])
        h['external_covariance']=EXTERNAL
        h['T_conditional_plus_reference_sigma']=[]
        for i,p in enumerate(h['T_prediction']):
            pm,c,s=conditional(z,U[i],CENTER)
            np.testing.assert_allclose(pm,h['motion'][i,2],atol=1e-8)
            np.testing.assert_allclose(c+s,p['full'],atol=1e-8)
            total=c+s+(EXTERNAL if i!=2 else 0.)
            h['T_conditional_plus_reference_sigma'].append(np.sqrt(np.diag(total)))
        if boot:
            # Same draws for X/J/T within each on/off and bright/faint group.
            rng=np.random.default_rng(SEED)
            numer=np.zeros((1024,2,6))
            for bright in (0,1):
                for mask in (on,~on):
                    m=(w[bright]!=0)&mask
                    coeff=w[bright,m]
                    if not len(coeff):
                        continue
                    random=rng.exponential(size=(1024,len(coeff)))*coeff
                    random*=coeff.sum()/random.sum(axis=1,keepdims=True)
                    numer[:,bright]+=random@y[m].reshape(-1,6)
            boot=np.concatenate([numer,numer[:,1:]-numer[:,:1]],axis=1).reshape(-1,3,3,2)
            ci=lambda x:np.percentile(x,[2.5,97.5],axis=0)
            h['T_member_95']=ci(boot[:,:,2])
            if paired:
                h['T_X_member_95']=ci(boot[:,:,2]-boot[:,:,0])
        if not paired:
            h['motion']=h['motion'][:,1:]
            h['bias']=h['bias'][:,1:]
        return h
    for key,a in [('half',alpha*.5),('full',alpha),('more',alpha*1.5)]:
        coeff=grad*np.where(on,1.,-a)
        norm=coeff.sum(1)
        if min(norm)>0:
            data[key]=evaluate(coeff/norm[:,None],key=='full')
    for k,extra in [('matched',[]),('legacy_color',[np.floor(z.cmd_color/.25)])]:
        w=balance(z,CENTER,[z.stratum]+extra)
        if w is not None:
            data[k]=evaluate(w,False)
    return data


def run(a):
    src=a.dir/'private_historical_ngc.parquet'
    root=a.root
    info=read(a.dir/'science.json')
    require(sha(src)==info['files'][src.name] and info['baseline_T']==PIN,'new cut signature')
    require(sha(root/'v2.23/release.json')==PARENT,'old release')
    path=root/'v2.16/new/private_cluster.parquet'
    prior=pd.read_parquet(path).set_index(KEY)
    g=pd.read_parquet(src)
    t=prior.loc[g.physical_id]
    for k in ['on','faint','stratum']:
        np.testing.assert_array_equal(t[k],g[k])
    for k in ['cmd_ra','cmd_dec','cmd_color','cmd_R','cmd_mag']:
        g[k]=t[k].to_numpy()
    require(g.physical_id.is_unique and len(g)==info['ngc']['actual_hit'],'key attrition')
    require(g.cmd_mag.between(18.,23.,inclusive='left').all() and g.cmd_mag.ge(21.).eq(g.faint).all(),
            'bright faint registration')
    require((g.cmd_R.between(*LIMITS[:2],inclusive='left')==g.on).all() and
            (g.cmd_R.between(*LIMITS[2:],inclusive='left')==~g.on).all(),'frozen CMD')
    mask,sig=selection_mask(root)
    require(bool(sig) and sig==info['mask'],'require native-area signature')
    geom=area(mask,OLD,LIMITS)
    alpha=geom[0,1]/geom[1,1]
    cut=g[observed(mask,g.cmd_ra,g.cmd_dec)]
    result=dict(geometry=geom,alpha=alpha,available=len(g),retained=len(cut),
        order={'A':['J','T'],'paired':['X','J','T']},reference=VALUE,
        anchor=PIN,cut=sha(src),history=sha(path),mask=sig,seed=SEED,
        script=sha(__file__),A=samples(cut,alpha,False),paired=samples(cut,alpha,True))
    save(a.out,result)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--dir',type=Path,required=True)
    p.add_argument('--root',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    args=p.parse_args()
    require(__debug__ and os.getenv('SLURM_JOB_ID'),'allocated node required')
    os.umask(0o077)
    run(args)
