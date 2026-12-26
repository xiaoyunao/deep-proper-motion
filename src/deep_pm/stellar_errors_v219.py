"""Absolute and centred accuracy, grouped coverage and cross-catalogue sensitivity."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t as student
from .unified_model_v212 import clean
from .io import digest,read_summary,save_json
from .stellar_replay_v219 import D, archive
from .stellar_floor_v218 import _select

GROUPS=('origin','early','late')
MAG=[0,18,19,20,21,22,23,23.5]
RATE=['c1_E','c1_N','c95_E','c95_N','over3_E','over3_N','joint68','joint95']
CHI=-2*np.log([1-.6827,.05])


def residual_cov(c,errors,rho):
    """C(J−X) with optional paired whitened errors, no assumption of identity."""
    c=np.asarray(c).reshape(-1,2,2)
    if errors is None:return c
    d=np.eye(2)[None]*errors[:,:,None]
    cross=rho*(np.linalg.cholesky(c)@d)
    return c+d@d-cross-cross.transpose(0,2,1)


def hits(y,c):
    z=y/np.sqrt(c.diagonal(axis1=1,axis2=2))
    r2=(y*np.linalg.solve(c,y[...,None])[...,0]).sum(1)
    return z,np.column_stack([abs(z)<=1,abs(z)<=1.95996398454,abs(z)>3,r2[:,None]<=CHI])


def limits(f,x):
    out={}
    for tag in GROUPS:
        code,ids=pd.factorize(f[tag])
        assert (code>=0).all()
        n=np.bincount(code)
        r=dict(g=len(n),eff=len(f)**2/(n@n),max_fraction=n.max()/len(f))
        if len(n)>=5:
            sums=np.stack([np.bincount(code,weights=v) for v in x.T],axis=1)
            loo=(sums.sum(0)-sums)/(len(f)-n[:,None])
            w=student.ppf(.975,len(n)-1)*np.sqrt(len(n)-1)*loo.std(0)
            r.update(lo=np.maximum(x.mean(0)-w,0),hi=np.minimum(x.mean(0)+w,1))
        out[tag]=r
    return out


def measure(g,external=False,full=True):
    y=g[['Je','Jn']].to_numpy(float)
    r=np.linalg.norm(y,axis=1)
    m=np.median(y,0)
    s=dict(n=len(g),median=m,nmad=1.4826*np.median(abs(y-m),0),p68=np.percentile(r,68),
           tail20=np.mean(r>20),p95=np.percentile(r,95))
    err=g[['error_e','error_n']].to_numpy(float) if external else None
    ok=(np.isfinite(err)&(err>=0)).all(1) if external else np.ones(len(y),bool)
    s['usable']=ok.sum()
    if not ok.any():return s
    c=np.stack(g.Jcov[ok]).reshape(-1,2,2)
    assert np.allclose(c,c.transpose(0,2,1)) and (np.linalg.eigvalsh(c)>0).all()
    W=residual_cov(c,err[ok] if external else None,0)
    z,h=hits(y[ok],W)
    s.update(z=np.median(z,0),width=1.4826*np.median(abs(z-np.median(z,0)),0),rates=h.mean(0),
             centred=hits(y[ok]-np.median(y[ok],0),W)[1].mean(0),
             groups=limits(g[ok],h.astype(float)))
    if full:
        s.update(mult68=np.quantile(abs(z),.6827,axis=0),mult95=np.quantile(abs(z),.95,axis=0)/1.95996398454,
                 quantiles=np.quantile(abs(z),np.arange(1,100)/100.,axis=0))
        if external:
            s['sensitivity']={str(rho):hits(y[ok],residual_cov(c,err[ok],rho))[1].mean(0) for rho in (-.5,.5)}
    return s


def read(stage):
    src=D/f'private_{stage}.parquet'
    note=read_summary(D/f'replay_{stage}.json')
    assert digest(src)==note['sha']
    f=pd.read_parquet(src,columns=('sid sample origin early late Je Jn Jcov r refmag px span nnights nruns dom '
        'raw lever color pointlike input density has_neighbour_competition n_core n_k n_l n_m error_e error_n Te Tn').split())
    f['camera']=f.dom.str.split('/').str[0]
    f['stage']=stage
    f['mag']=pd.cut(f.r,MAG,right=False,labels=['lt18','18','19','20','21','22','23']).astype('string').fillna('NA')
    f['scans']=np.where(f.nruns>1,'repeat','single')
    return f


def report(stage):
    f=read(stage)
    note=dict(stage=stage,metrics=RATE,units='mas/yr',total=len(f),groups=GROUPS,
              signature=digest(D/f'replay_{stage}.json'),worker=digest(Path(__file__)),
              bins=MAG,pm={},margins={},cells={},heldout={})
    p=D/f'private_{stage}_pred.parquet'
    assert digest(p)==read_summary(D/f'replay_{stage}.json')['pred']
    t=pd.read_parquet(p).merge(f[['sid','sample','origin','early','late','r','mag']],on='sid',validate='m:1')
    for (tag,role),g in t.groupby(['task','sample']):
        z=note['heldout'].setdefault(tag,{})
        z[role]={'all':measure(g)}
        for mag,h in g.groupby('mag'):
            if len(h)>=30:z[role][mag]=measure(h,False,False)
    for role,g in f.groupby('sample'):
        ext=role in ('GPS1+','HLC')
        a=note['pm'][role]={'all':measure(g,ext)}
        for mag,h in g.groupby('mag'):
            if len(h)>=10:a[mag]=measure(h,ext)
        cells=note['cells'][role]={}
        for key,h in g.groupby(['mag','scans','camera']):
            if len(h)>=30:cells['|'.join(key)]=measure(h,ext,False)
        split=dict(night=pd.cut(g.nnights,[0,2,5,10,np.inf]),span=pd.cut(g.span,[0,10,15,20,np.inf]),
                   lever=pd.cut(g.lever,[0,.3,.5,.8,1.01]),band=g.dom,
                   color=pd.cut(g.color,[-np.inf,0,1,2,np.inf]),near=g.has_neighbour_competition,
                   density=pd.cut(g.density,[0,500,1000,2000,4000,np.inf]),point=g.pointlike)
        if role=='GPS1+':split['source']=g.input
        if role=='test':split['parallax']=pd.cut(g.px,[-np.inf,0,1,5,np.inf])
        for name in ('n_k','n_l','n_m'):
            split[name]=np.select([g.n_core.isna(),g.n_core.eq(0),g[name].eq(0),g[name].eq(g.n_core)],
                                  ['missing','none','off','all'],'partial')
        margins=note['margins'][role]={}
        for name,v in split.items():
            margins[name]={str(key):measure(h,ext,False) for key,h in g.groupby(v,observed=True,dropna=False) if len(h)>=30}
    save_json(D/f'errors_{stage}.json',clean(note))
    print('errors',stage,len(f),flush=True)


def common(a,b,keys,cols=('Je','Jn')):
    # Stable one-to-one within strata, without using the residual to choose a record.
    def order(f):
        u=f.dropna(subset=keys).copy()
        u['_id']=pd.util.hash_pandas_object(u[['stage','sid']],index=False)
        u=u.sort_values('_id')
        u['rank']=u.groupby(keys,observed=True).cumcount()
        return u.set_index(keys+['rank'],drop=False)
    u,v=order(a),order(b)
    ids=u.index.intersection(v.index)
    def stats(f):
        y=f[list(cols)].to_numpy(float)
        if len(y)<5:return {'n':len(y)}
        return dict(n=len(f),blocks=f.origin.nunique(),runs=f.early.nunique(),nights=f.late.nunique(),
                    median=np.median(y,0),p68=np.quantile(np.linalg.norm(y,axis=1),.68),
                    nmad=1.4826*np.median(abs(y-np.median(y,0)),axis=0))
    return dict(before=[stats(a),stats(b)],paired=[stats(u.loc[ids]),stats(v.loc[ids])])


def camera():
    pm=[]; gaia=[]; out={}
    for stage in archive.ROOTS:
        f=read(stage)
        pm.append(f)
        src=archive.D/f'private_{stage}_visits.parquet'
        assert digest(src)==read_summary(archive.D/f'audit_{stage}.json')['sha'][1]
        z=pd.read_parquet(src,columns='sid group kind night observation_time x y raw_e raw_n pointlike'.split())
        z=z[z.pointlike.eq(True).fillna(False)].reset_index(drop=True)
        ix=_select(z)[0]['nsc'][0]
        h=z.iloc[ix][['sid','kind','x','y','raw_e','raw_n']].merge(f,on='sid',validate='1:1')
        assert h['sample'].eq('test').all()
        h['dom']=h.kind
        h['camera']=h.kind.str.split('/').str[0]
        h['raw']=np.hypot(h.raw_e,h.raw_n)/np.sqrt(2)
        gaia.append(h)
    f=pd.concat(pm,ignore_index=True)
    for name,g in [('T_visit',pd.concat(gaia,ignore_index=True)),('J_pm',f[f['sample'].eq('QSO')].copy())]:
        g['time']=np.floor(g.span/3)
        g['noise']=np.floor(np.log2(g.raw.clip(lower=.5))*2)
        g['lum']=np.floor(g.r*2)
        keys=['time','noise','lum','dom']
        s=out[name]={'mix':pd.crosstab(g.stage,g.camera).to_dict('index')}
        cols=('x','y') if name=='T_visit' else ('Je','Jn')
        for label in ['new','fresh','extra']:
            h=g[g.camera.eq('DECam')]
            s[label]=common(h[h.stage.eq('dev')],h[h.stage.eq(label)],keys,cols)
    # Old HLC attribution only. Require the same field and actual scan before matching covariates.
    h=f[f.stage.eq('extra')].copy()
    h['time']=np.floor(h.span/3)
    h['noise']=np.floor(np.log2(h.raw.clip(lower=.5)))
    h['colour']=np.floor(h.color*2)
    a=h[h['sample'].eq('HLC') & h.r.ge(22.5)&h.r.lt(23)]
    out['HLC']={}
    for key,b in [('bright',h[h['sample'].eq('HLC') & h.r.ge(20)&h.r.lt(21)]),
                  ('QSO',h[h['sample'].eq('QSO') & h.r.ge(22.5)&h.r.lt(23)]),
                  ('held',h[h['sample'].eq('held')])]:
        result=out['HLC'][key]={}
        for idx,keys in enumerate([['origin'],['origin','early','time','dom'],
                                  ['origin','early','time','dom','noise'],['origin','early','time','dom','noise','colour']]):
            result[idx]={m:common(a,b,keys,(m+'e',m+'n')) for m in 'JT'}
    save_json(D/'camera.json',clean(out))
