"""Matched external stars. Conditional trends are descriptive, never a PM correction."""
from pathlib import Path
import os
from concurrent.futures import ProcessPoolExecutor
import pandas as pd
import numpy as np
from scipy.optimize import minimize
from .final_pairs_v211 import lookup,hist
from .io import read_summary,save_json,digest
from .chromatic_verify_v29 import uncertainty

def trend(x,y,width=2):
    x=np.asarray(x); y=np.asarray(y)
    edges=np.arange(-20,20+width,width)
    ii=np.searchsorted(edges,x,side='right')-1
    g=pd.DataFrame({'x':x,'y':y,'i':ii}).dropna()
    p=g[g.i.between(0,len(edges)-2)].groupby('i').y.agg(['median','size'])
    p=p[p['size']>=30]
    a=-20+width*(p.index.to_numpy()+.5)
    return dict(bins=np.c_[a,p['median'],p['size']],slope=np.polyfit(a,p['median'],1)[0] if len(p)>=6 else None)

def latent(x,y,s,t,rho,seed):
    # Estimate a scale mixture for true motions using x with known heteroscedastic errors.
    # Conditional E[Y|X,k] accounts for shared error, not just regression dilution.
    rng=np.random.default_rng(seed)
    center=np.median(x)
    v=np.array([.5,2.,5.,10.,20.,45.,120.,500.])**2
    dx=x[:,None]-center
    a=v+s[:,None]**2
    p=np.exp(-.5*dx**2/a)/np.sqrt(a)
    p=np.maximum(p,1.e-280)
    pi=np.full(len(v),1/len(v))
    for _ in range(32):
        q=p*pi
        q/=q.sum(1,keepdims=True)
        pi=q.mean(0)
    cross=rho*(s*t)[:,None]
    def conditional(b):
        k=(b*v+cross)/a
        var=(t[:,None]**2+b*b*v-k*k*a).clip(1.e-10)
        return k*dx,var
    def loss(ab):
        m,c=conditional(ab[1])
        ll=np.sum(q*np.exp(-.5*(y[:,None]-ab[0]-m)**2/c)/np.sqrt(c),axis=1)
        return -np.log(ll.clip(1.e-280)).mean()
    fit=minimize(loss,[np.median(y),1.],method='L-BFGS-B',bounds=[(None,None),(-3.,3.)])
    m,c=conditional(1.)
    rows=np.arange(len(y))
    sim=[]
    for j in range(20):
        i=(q.cumsum(1)<rng.random((len(y),1))).sum(1).clip(max=len(v)-1)
        pred=np.median(y)+m[rows,i]+np.sqrt(c[rows,i])*rng.normal(size=len(y))
        sim.append(pred)
    return dict(n=len(y),rho=rho,center=center,proportions=pi,intercept=fit.x[0]-fit.x[1]*center,
       scale=fit.x[1],converged=bool(fit.success),pred=np.stack(sim))

def inference(task):
    name,axis,tag=task
    f=PAIRS[name]
    x=f['adopted_'+axis].to_numpy()
    y=f['other_'+axis].to_numpy()
    s=f['master_'+axis].to_numpy()
    t=f['error_'+axis].to_numpy()
    valid=np.isfinite(x+y+s+t)&(s>0)&(t>0)
    if tag=='long':valid &= (f.span_years>=10).to_numpy()&(s<7)&(t<12)
    if valid.sum()<300:return
    x,y,s,t=[v[valid] for v in (x,y,s,t)]
    mag=f.r.to_numpy()[valid]
    grp=f.source_flag.to_numpy()[valid]
    buckets=pd.factorize(pd.MultiIndex.from_arrays([np.floor(mag),grp]))[0]
    out=[]
    for rho in [0.,.25,.5]:
        z=np.zeros((20,len(x)))
        items=[]
        for b in np.unique(buckets):
            i=np.flatnonzero(buckets==b)
            if len(i)<200:continue
            h=latent(x[i],y[i],s[i],t[i],rho,211+int(b))
            z[:,i]=h.pop('pred')
            items.append(dict(mag=int(mag[i[0]]),flag=str(grp[i[0]]),**h))
        keep=np.any(z!=0.,axis=0)
        if not keep.any():continue
        slopes=[trend(x[keep],v[keep])['slope'] for v in z]
        out.append(dict(rho=rho,fit=items,observed=trend(x[keep],y[keep])['slope'],
                  inverse=trend(y[keep],x[keep])['slope'],predicted=np.percentile(slopes,[16,50,84]) if all(a is not None for a in slopes) else None))
    return dict(name=name,axis=axis,selection=tag,sensitivity=out)

def tag_gps(flag):
    return {0:'PS1',5:'PS1+2MASS',10:'SDSS',15:'SDSS',20:'Gaia',25:'Gaia',30:'SDSS+Gaia',35:'SDSS+Gaia'}.get(flag,'unknown')

def read_pairs(b):
    root=b/'v2.9/adopted/v2.8/adoption/science'
    ticket=read_summary(b/'v2.10/pairs.json')['sha']
    frames={}
    for name in ['GPS1+','HLC']:
        p=root/('private_'+name+'.parquet')
        assert digest(p)==ticket[name]
        f=pd.read_parquet(p)
        if name=='HLC':
            a=b/'v2.4/joint/assessment/s82/private_pairs.parquet'
            assert digest(a)==read_summary(b/'v2.6/public/v26_stripe82_all_owners_summary.json')['hlc']
            f=f.merge(pd.read_parquet(a,columns=['identity','se_e','se_n']),on='identity',how='left',validate='one_to_one')
            f=f.rename(columns=dict(se_e='error_e',se_n='error_n',pm_e='other_e',pm_n='other_n'))
            f['source_flag']='HLC'
        else:
            f=f.rename(columns=dict(rmag='r',pmxRA='other_e',pmxDE='other_n',e_pmxRA='error_e',e_pmxDE='error_n'))
            f['source_flag']=f.Flag.map(tag_gps)
        assert f.loc[f.matched,'ground_id'].is_unique
        for axis in 'en':
            m=f.loc[f.matched]
            np.testing.assert_allclose(m['dm_'+axis],m['adopted_'+axis]-m['other_'+axis],atol=1e-9)
        f['speed']=np.hypot(f.other_e,f.other_n)
        frames[name]=f
    geo=lookup(b,pd.concat([f.loc[f.matched,'ground_id'] for f in frames.values()]))
    out={}
    for name,f in frames.items():
        d=f.merge(geo.rename(columns={'physical_id':'ground_id','mode':'registered_mode'}),on='ground_id',how='left',validate='many_to_one')
        assert d.loc[d.matched,'registered_mode'].eq(d.loc[d.matched,'mode']).all()
        out[name]=d
    return out

def describe(f):
    z=dict(n=len(f),axes={})
    for ax in 'en':
        x,y=f['adopted_'+ax],f['other_'+ax]
        d=x-y
        z['axes'][ax]=dict(y_x=trend(x,y),x_y=trend(y,x),diff_mean=trend((x+y)*.5,d),
           percentiles=np.percentile(d,[.5,16,50,84,99.5]),nmad=1.4826*np.median(abs(d-np.median(d))),
           median_errors=[float(v.median()) if v.notna().any() else None for v in (f['master_'+ax],f['error_'+ax])])
    return z

def analyse(b,frames,work):
    global PAIRS
    PAIRS={}
    bins=np.arange(-120,121)
    summary={}
    for name,f in frames.items():
        m=f[f.r.ge(21)&f.r.lt(23.5)]
        a=m[m.matched].copy()
        c=a[a.zone.eq(3)&a.early.eq(True)&a.late.eq(True)&a.status.eq('finite')].copy()
        assert c['mode'].str.startswith('joint').all()
        PAIRS[name]=c
        print(name,len(f),len(m),len(a),len(c),flush=True)
        rows=[]
        for title,sub in [('all',a),('main',c)]:
            rows.append(dict(label=title,**describe(sub),old_bin=[trend(sub['adopted_'+ax],sub['other_'+ax],1)['slope'] for ax in 'en']))
        choices={'mode':a['mode'],'magnitude':pd.cut(c.r,[21,22,22.5,23,23.5],right=False),
              'external_sigma':pd.cut(c[['error_e','error_n']].max(axis=1),[0,5,10,20,40,np.inf]),
              'our_sigma':pd.cut(c[['master_e','master_n']].max(axis=1),[0,5,10,20,40,np.inf]),
              'years':pd.cut(c.span_years,[0,5,10,15,20,np.inf],right=False),
              'inputs':c.source_flag,'nights':pd.cut(c.nsc_nights,[0,3,6,10,20,np.inf],right=False)}
        if name=='GPS1+':choices.update(flag=c.Flag,Nobs=pd.cut(c.Nobs,[0,5,10,20,np.inf],right=False))
        for tag,group in choices.items():
            for k,g in (a if tag=='mode' else c).groupby(group,observed=True):
                if len(g)>=30:rows.append(dict(label=tag+'='+str(k),**describe(g)))
        compare={}
        for key,col in [('catalogue','pm'),('mcmc','pmM')]:
            if col+'RA' in c and col+'DE' in c:
                for ax,cc in zip('en',['RA','DE']):
                    z=c[c[col+cc].notna()]
                    if len(z):compare[key+ax]=dict(n=len(z),slope=trend(z['adopted_'+ax],z[col+cc])['slope'])
        displays={}
        for ax in 'en':
            x='adopted_'+ax
            v=c[[x,'other_'+ax]].abs().max(axis=1)
            displays[ax]=dict(paired=hist(c,x,'other_'+ax,bins,bins),residual=hist(c,x,'dm_'+ax,bins,bins),
                  outside45=int((v>45).sum()),outside120=int((v>120).sum()))
        summary[name]=dict(parent=uncertainty(m),main=uncertainty(c),stats=rows,alt=compare,
            raw_missing={k:int(c[k].isna().sum()) for k in ['Flag','Nobs','error_e','error_n'] if k in c},
            counts=f.groupby(['matched','mode'],observed=True).size().rename('n').reset_index().to_dict('records'),
            flags=c.source_flag.value_counts().to_dict(),plots=displays)
    with ProcessPoolExecutor(max_workers=8) as pool:
        checks=list(pool.map(inference,[(k,t,z) for k in PAIRS for t in 'en' for z in ['all','long']]))
    save_json(work/'external.json',dict(samples=summary,latent=checks))

def run(b):
    w=b/'v2.11'
    frames=read_pairs(b)
    for name,f in frames.items():
        f.to_parquet(w/('private_'+name+'.parquet'),index=False,compression='zstd')
    save_json(w/'external_inputs.json',{k:digest(w/('private_'+k+'.parquet')) for k in frames})
    analyse(b,frames,w)
if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
