"""One paired evaluation on sealed predictions. Deterministic delete-group inference."""
from pathlib import Path
import os,sys
import numpy as np
import pandas as pd
import healpy as hp
from scipy.stats import t
from .accept_quality_v223 import clean
from .io import read_summary,save_json,digest
from .roles_v224 import db224

def order_complement(x,g,p):
    # All type-7 delete-group quantiles via ranks of sorted positions outside group k
    ix=np.argsort(x,kind='stable')
    x=x[ix];g=g[ix]
    counts=np.bincount(g)
    pos=np.argsort(g,kind='stable')
    q=(len(x)-counts-1)*p
    start=counts.cumsum()-counts
    adj=pos-np.arange(len(pos))+np.repeat(start,counts)
    def get(k):
        # adj concatenated monotone sequences, one per group
        u=np.searchsorted(adj+g[pos]*len(x),k+np.arange(len(counts))*len(x),side='right')-start
        return x[k+u]
    a=q.astype(int)
    return get(a)*(1-q+a)+get(np.ceil(q).astype(int))*(q-a)

def groups(f):
    return dict(sky=hp.ang2pix(8,f.ra_deg.to_numpy(),f.dec_deg.to_numpy(),lonlat=True),
                run=f.run.fillna('?').to_numpy(),night=f.night.fillna('?').to_numpy())

def interval(x,v,n):
    k=len(n)
    eff=n.sum()**2/(n@n)
    se=np.std(v,axis=0)*np.sqrt(k-1)
    ok=eff>=5-1.e-12 and n.max()/n.sum()<.5
    r=t.ppf(.975,k-1)*se
    b=t.ppf(1-.05/8,k-1)*se
    return dict(groups=k,neff=eff,concentration=n.max()/n.sum(),valid=ok,se=se,lo=x-r,hi=x+r,
                bonf_lo=x-b,bonf_hi=x+b)

def env(point,blocks):
    ok=[x for x in blocks.values() if x['valid']]
    return dict(point=point,block=blocks,valid=bool(ok) and len(ok)==len(blocks)==3,
                **({k:fun([x[k] for x in ok],axis=0) for k,fun in [('lo',np.min),('hi',np.max),
                       ('bonf_lo',np.min),('bonf_hi',np.max)]} if ok else {}))

def methods(f,all_methods=True):
    x=f[['pm_e','pm_n']].to_numpy(float)
    m=dict(J=x)
    for key in ('low','z','null','const','galaxy','faint','strict') if all_methods else ('low','z'):
        if key+'_e' in f:m[key]=x-f[[key+'_e',key+'_n']].to_numpy(float)
    return m

def stat(y):
    dist=np.linalg.norm(y,axis=1)
    return np.r_[np.median(y,axis=0),np.quantile(dist,.68),np.mean(dist>20)]

def paired(m,f):
    # order: E,N,P68,tail, delta E,N, relative P68 change, delta tail, delta abs E,N
    def add(a,b):
        return np.concatenate([a,a[...,:2]-b[...,:2],(a[...,2]/b[...,2]-1)[...,None],
                               (a[...,3]-b[...,3])[...,None],abs(a[...,:2])-abs(b[...,:2])],axis=-1)
    raw={k:stat(y) for k,y in m.items()}
    pts={k:add(x,raw['J']) for k,x in raw.items()}
    blocks={k:{} for k in m}
    for tag,ix in groups(f).items():
        g=pd.factorize(ix)[0];n=np.bincount(g)
        if len(n)<2:continue
        for k,y in m.items():
            d=np.linalg.norm(y,axis=1)
            p=np.column_stack([order_complement(y[:,0],g,.5),order_complement(y[:,1],g,.5),
                               order_complement(d,g,.68),((d>20).sum()-np.bincount(g,weights=d>20))/(len(y)-n)])
            if k=='J':base=p
            blocks[k][tag]=interval(pts[k],add(p,base),n)
    return {k:env(pt,blocks[k]) for k,pt in pts.items()}

def spatial(m,f,ns=32):
    pix=hp.ang2pix(ns,f.ra_deg.to_numpy(),f.dec_deg.to_numpy(),lonlat=True)
    pc,n=np.unique(pix,return_counts=True)
    good=pc[n>=10]
    if len(good)<2:return dict(cells=len(good))
    sums={k:(pd.DataFrame(y).groupby(pix).median().loc[good].to_numpy()**2).sum(1) for k,y in m.items()}
    vec=np.column_stack(list(sums.values()))
    def report(rms):
        return np.concatenate([rms,1-rms/rms[...,:1],
            (1-rms[...,2:3]/rms[...,1:2]),(1-rms[...,2:3]/rms[...,3:4])],axis=-1)
    point=report(np.sqrt(vec.mean(0)))
    blocks={}
    for tag,ix in groups(f).items():
        if tag=='sky':
            ix=hp.ang2pix(8,*hp.pix2ang(ns,good,lonlat=True),lonlat=True)
        else:
            # Assign entire cells to the modal observation for this field statistic only.
            a=pd.DataFrame(dict(p=pix,g=ix)).groupby(['p','g']).size().reset_index(name='n')
            ix=a.sort_values('n',ascending=False,kind='stable').drop_duplicates('p').set_index('p').loc[good,'g'].to_numpy()
        g=pd.factorize(ix)[0];cnt=np.bincount(g)
        if len(cnt)<2:continue
        u=np.column_stack([np.bincount(g,weights=v) for v in vec.T])
        blocks[tag]=interval(point,report(np.sqrt(np.maximum(0,(vec.sum(0)-u)/(len(vec)-cnt[:,None])))),cnt)
    return dict(cells=len(good),n=n[n>=10].sum(),order=list(m),**env(point,blocks))

def diag(f,y,k):
    med=np.median(y,0);dist=np.linalg.norm(y,axis=1)
    out=dict(median=med,mean=y.mean(0),nmad=np.median(abs(y-med),axis=0)*1.4826,
             p=np.quantile(dist,[.68,.90,.95]),pc=np.quantile(np.linalg.norm(y-med,axis=1),.68),
             tail=(dist>20).mean(),tail_count=(dist>20).sum())
    if k not in ['J','low','z']:return out
    if 'obs_gi' in f:
        col=f.obs_gi.to_numpy(float);r=f.r.to_numpy(float)
        use=np.isfinite(r+col)
        if use.sum()>=10:
            X=np.column_stack([np.ones(len(f)),r-21,col-.7])[use]
            v=y[use];a=np.linalg.lstsq(X,v,rcond=None)[0]
            for _ in range(6):
                w=1/np.maximum(1,np.linalg.norm(v-X@a,axis=1)/12)
                a=np.linalg.lstsq(w[:,None]*X,w[:,None]*v,rcond=None)[0]
            out.update(slopes=a[1:],n_slope=use.sum())
    base=f[['ve','vn','cen']].to_numpy(float)
    z=np.zeros_like(base) if k=='J' else f[[k+'ve',k+'vn',k+'cen']].to_numpy()
    keep=np.isfinite(base+z).all(1)&(base[:,0]>0)&(base[:,1]>0)
    if keep.any():
        a,b,c=(base+z)[keep].T
        p,q=y[keep].T
        valid=(a*b>c*c)
        s=y[keep]/np.sqrt((base+z)[keep,:2])
        rho2=(b*p*p-2*c*p*q+a*q*q)[valid]/(a*b-c*c)[valid]
        out.update(cov_n=keep.sum(),ellipse_n=valid.sum(),sigma=np.median(np.sqrt((base+z)[keep,:2]),0),
            coverage=[(abs(s)<=v).mean(0) for v in (1,2,3)],z_nmad=1.4826*np.median(abs(s-np.median(s,0)),0),
            ellipse=[(rho2<=-2*np.log(1-u)).mean() for u in (.68,.95)] if len(rho2) else [])
        if k!='J':
            # Only marginal sensitivity. Correlation between J and its zero predictor is unknown.
            out['correlation']={str(rho):(abs(y[keep])<=np.sqrt((base+z)[keep,:2]-
                     2*rho*np.sqrt((base*z)[keep,:2]))).mean(0) for rho in (-.5,.5)}
    return out

def summary(f,full=True,ci=False):
    if len(f)<5:return dict(n=len(f))
    m=methods(f,full)
    z={k:diag(f,y,k) for k,y in m.items()}
    if ci:z['intervals']=paired({k:m[k] for k in ['J','low','z']},f)
    return dict(n=len(f),supported=f.supported.sum(),local=f.local.sum(),**z)

def mask_stats(f):
    a=f[f.local]
    names=['neff','count','nearest','distance','maxw','early','late','nonshared','lev',
           'permuted','donor_run','donor_night','donor_run_drop','donor_night_drop','noise']
    return dict(n=len(f),supported=f.supported.sum(),local=len(a),
      quantiles={k:np.nanquantile(a[k],[.16,.5,.84]) for k in names if k in f and len(a)})

def balanced(f,dev):
    keys=['pix','mag','family','cstar','colour']
    size=dev.groupby(keys,observed=True).size()
    rng=np.random.default_rng(224)
    t=f.iloc[rng.permutation(len(f))].copy()
    cap=size.reindex(pd.MultiIndex.from_frame(t[keys]),fill_value=0).to_numpy()
    return t.loc[t.groupby(keys,observed=True).cumcount().to_numpy()<cap]

def science(f,dev):
    out=summary(f,True,True)
    out['mask']=mask_stats(f)
    if len(f)<10:return out
    out['spatial']=spatial(methods(f),f)
    out['coarse']=spatial(methods(f),f,16)
    local=f[f.local]
    sub={'local':local,'no_local':f[~f.local],'J_fallback':f[~f.supported],
        'permutation':local[local.permuted>.9999],'galaxy':f[f.match],'strict':f[f.strict],
        'confirmed':f[f.confirmed],'supplement':f[~f.confirmed],'point':f[f.pointlike.eq(True)],
        'balanced':balanced(f,dev)}
    for grp,mask in [('early',local.early>=.5),('late',local.late>=.5),('different',local.nonshared>=.5),
                     ('near',local.distance<.21),('far',local.distance>=.21)]:
        sub[grp]=local[mask]
    out['strata']={k:summary(a,True,k in ('local','no_local','confirmed')) for k,a in sub.items()}
    for k in ('permutation','galaxy','local','point','balanced','confirmed'):
        a=sub[k]
        if len(a)>10:out['strata'][k]['spatial']=spatial(methods(a),a)
    out['folds']={int(k):summary(a,False) for k,a in f.groupby('fold')}
    return out

def read(d,db,key):
    r=read_summary(d/'public/predict.json')
    path=d/f'private_{key}_predictions.parquet'
    assert digest(path)==r['products'][key]['sha']
    db.read_parquet(str(path)).create_view('pred',replace=True)
    return r['products'][key]['n']

def coverage(d,db):
    n=read(d,db,'candidates')
    f=db.sql(f"""select p.supported,p.local,i.r,i.ra_deg,i.dec_deg,i.cam,i.obs_gi from pred p
       inner join read_parquet('{d}/private_candidates.parquet') i using(physical_id)""").df()
    assert n==len(f)
    def measure(x):
        n=len(x)
        if n<5:return [n]
        y=x[['supported','local']].to_numpy(float)
        return [n,y.sum(0),y.sum(0)*512,1.96*np.sqrt(y.sum(0)*511*512),
                 y.mean(0),1.96*y.std(0)/np.sqrt(n)]
    out=dict(sample=measure(f),sampling=512,maps={},cam={},colour={},r={})
    for name,a in [('cam',f.cam),('colour',pd.cut(f.obs_gi,[-np.inf,0,.5,1,1.5,2,np.inf]).astype(str)),
                   ('r',np.floor(f.r).clip(18,23))]:
        for k,t in f.groupby(a):out[name][str(k)]=measure(t)
    for ns in (16,32):
        pix=hp.ang2pix(ns,f.ra_deg.to_numpy(),f.dec_deg.to_numpy(),lonlat=True)
        m=f[['supported','local']].groupby(pix).agg(['size','sum'])
        rows=np.column_stack([m.index,m.values[:,[0,1,3]]])
        out['maps'][ns]=rows[rows[:,1]>=10]
        # Fractional support per equal-area cell, normalised to prior fine-grid HQ occupied area.
        for threshold in (1,10):
            v=rows[rows[:,1]>=threshold]
            w=v[:,2:]/v[:,1,None]
            out[f'area{ns}n{threshold}']=dict(cells=len(v),f=w.mean(0),scaled=9775.83*w.mean(0),
                          sampling95=9775.83*1.96*np.sqrt((w*(1-w)/v[:,1,None]).sum(0))/len(v))
    return out

def gates(a):
    out={}
    for k in ['J','low','z']:
        e=a['intervals'][k]
        if not e['valid']:out[k]=dict(reason='support');continue
        s=a['spatial']
        ok=lambda m:bool(np.all(e[m+'lo'][:2]>=-.30)&np.all(e[m+'hi'][:2]<=.30))
        row=dict(zero=ok(''),joint=ok('bonf_'),risk=e['hi'][6]<=.03 and e['hi'][7]<=.002,
                 improved_axis=(e['hi'][8:]<0),adequate=s.get('valid',False))
        if row['adequate']:
            idx=len(s['order'])+s['order'].index(k)
            row.update(gain=s['point'][idx],significant=s['lo'][idx]>0,degraded=s['hi'][idx]<0)
            if k=='z':row.update(extra=all(s['lo'][-2:]>0))
        out[k]=row
    return out

def main(d):
    from .predict_v224 import assign
    dest=d/'public/evaluate.json'
    assert not dest.exists()
    out=dict(predictions=digest(d/'public/predict.json'),code=digest(Path(__file__)),samples={})
    with db224() as db:
        out['coverage']=coverage(d,db)
        n=read(d,db,'qso')
        i=d/'private_index.parquet';ro=d/'private_roles.parquet'
        f=assign(db.sql(f"""select p.* exclude(fold),i.* exclude(physical_id)
          from pred p inner join read_parquet('{i}') i using(physical_id)
          join read_parquet('{ro}') a using(physical_id) where a.role='test' and i.spec
          and not i.reference_used and not i.competition and not i.trained and not a.reserve
          order by i.physical_id""").df())
        assert f.physical_id.is_unique and len(f)==n
        dev=assign(db.sql(f"""select i.ra_deg,i.dec_deg,i.cam,i.pointlike,i.r,i.obs_gi
           from read_parquet('{i}') i join read_parquet('{ro}') a using(physical_id)
           where a.role='dev' and i.spec and i.r>=18 and i.r<23.5""").df())
    for r in (21,22):
        m=f[f.r.ge(r)&f.r.lt(r+1)]
        for label,a in [('all',m),('hq',m[m.high_quality])]:
            print('paired',r,label,len(a),flush=True)
            stat= science(a,dev)
            stat['gates']=gates(stat)
            out['samples'][f'{label}{r}']=stat
    out['trend']={}
    for col,values in [('r',f.mag/2),('colour',np.floor(f.obs_gi.clip(-.5,2.5)*2)/2)]:
        out['trend'][col]={str(k):summary(t,False,True) for k,t in f.groupby(values) if len(t)>=20}
    save_json(dest,clean(out))
    print('P1_SEALED',digest(dest))

if __name__=='__main__':
    assert __debug__ and os.environ['SLURM_JOB_ID']
    main(Path(os.environ['PSCRATCH'])/'deep-proper-motion/v2.24')
