"""Signed joint colour and magnitude response; all displacements local E,N in mas."""
import numpy as np
import pandas as pd
from .final_model_v211 import CORE,colour,checked
from .io import read_summary,digest

def candidate(b,static):
    checked(b)
    w=b/'v2.11'
    meta=read_summary(w/'models.json')
    name='joint' if static else 'core'
    p=w/(name+'.json')
    assert digest(p)==meta['files'][name]
    point=read_summary(p)
    gal=read_summary(b/'v2.10/galaxy.json')
    terms=[]; coeff=[]; draws=[]
    for role,m in [('point',point),('galaxy',gal)]:
        t=m['terms'] if role=='point' else [[k,'dcr'] for k in gal['kinds']]
        dev=np.array(m['reference_shift'])+m['noise']
        for i,(k,u) in enumerate(t):
            if k not in CORE or u not in ('dcr','ce','me','mn'):continue
            terms.append([k,u,role])
            coeff.append(m['coefficient'][i])
            draws.append(dev[:,i])
    a=np.stack(draws,axis=1)
    return dict(terms=terms,coefficient=coeff,reference_shift=a,noise=np.zeros_like(a),
                covariance=np.cov(a,rowvar=False),point_parent=digest(p),galaxy_parent=digest(b/'v2.10/galaxy.json'))

def support(f):
    # Require positive evidence of point-like morphology, with SDSS taking precedence.
    a=f.copy(deep=False)
    early=f.survey.eq('SDSS')
    score=f['shape'].map({'point':1.,'extended':-1.,'other':0.})
    s=score.where(early).groupby(f.physical_id).transform('mean')
    s=s.fillna(score.groupby(f.physical_id).transform('mean'))
    a['pointlike']=s.gt(0)
    a['chrom']=f.obs_gi.between(-1,4)&f.p22.between(0,.25)
    a['geom']=f.sec_z.between(1.,5.)&np.isfinite(f.ze)&np.isfinite(f.zn)
    a['magok']=f.r.between(16,23.5)&f.magnitude_error_median.between(0,.5)
    a['supported']=f.kind.isin(CORE)&((a.chrom&a.geom)|(a.magok&a.pointlike))
    a['dc']=(f.obs_gi-.7).fillna(0.)
    a['dm']=(f.r-21).fillna(0.)
    a['db']=0.
    a['p11']=a['p12']=0.
    a['p22']=f.p22.where(a.chrom,0.)
    return a

def design(f,terms):
    out=np.zeros((len(f),2,len(terms)))
    for i,(band,t,role) in enumerate(terms):
        flag=f.kind.eq(band)&f.pointlike.eq(role=='point')
        if t=='dcr':
            q=(flag&f.chrom&f.geom).to_numpy()
            out[q,:,i]=f.loc[q,['ze','zn']].to_numpy()*f.dc.to_numpy()[q,None]
        else:
            q=(flag&(f.chrom if t=='ce' else f.magok)).to_numpy()
            out[q,int(t=='mn'),i]=(f.dc if t=='ce' else f.dm).to_numpy()[q]
    return out

def trends(g,labels):
    # Same objects, within sky and magnitude strata. Magnitude coefficient uses observed r.
    z=g.loc[g.r.between(16,23.5)&g.obs_gi.between(-1,4)].copy()
    if len(z)<60:return dict(n=len(z))
    cols=['obs_gi','r']+[v+j for v in labels for j in 'en']
    x=z[cols].copy()
    x.iloc[:,2:]=x.iloc[:,2:].clip(-20,20)
    x-=x.groupby([z.cell,np.floor(z.r)]).transform('mean')
    w=np.linalg.lstsq(x.to_numpy()[:,:2],x.to_numpy()[:,2:],rcond=None)[0]
    return dict(n=len(z),colour=w[0].reshape(-1,2),magnitude=w[1].reshape(-1,2))

def clean(v):
    if isinstance(v,dict):return {str(k):clean(i) for k,i in v.items()}
    if isinstance(v,(np.ndarray,list,tuple)):return [clean(i) for i in v]
    if isinstance(v,(np.bool_,np.integer)):return v.item()
    if isinstance(v,(float,np.floating)):return float(v) if np.isfinite(v) else None
    return v
