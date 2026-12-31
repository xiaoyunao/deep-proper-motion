"""Read-back using private column caches, independent clipping and fixed density bins."""
import os,json,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import healpy as hp
assert os.environ["SLURM_JOB_ID"] and __debug__
v=Path(os.environ['v'])
sky=v/'public/sky'
rng=np.random.default_rng(230)
def clip(x):
    ok=np.ones(len(x),bool)
    for _ in range(5):
        y=x[ok]
        ok &= abs(x-np.median(y))<=3*y.std()
    return ok
def hide(a):
    return np.where((a>0)&(a<10),-1,a).tolist()
def hist(x,y):
    edges=np.arange(-60,61,2)
    h=np.histogram2d(x,y,bins=(edges,edges))[0].astype(int)
    x1=np.histogram(x,edges)[0];y1=np.histogram(y,edges)[0]
    inside=(x>=-60)&(x<=60)
    spill=[int((x<-60).sum()),int((x>60).sum()),int((inside&(y<-60)).sum()),int((inside&(y>60)).sum())]
    assert h.sum()+sum(spill)==len(x)
    return dict(n=len(x),invalid=0,edges=edges.tolist(),order=['E','N'],matrix=hide(h),overflow=spill,
                hidden=int(h[h<10].sum()),margins=[hide(x1),hide(y1)],marginal_hidden=[int(u[u<10].sum()) for u in (x1,y1)],
                marginal_outside=[int(len(x)-u.sum()) for u in (x1,y1)],median=np.median([x,y],axis=1).tolist(),
                mean=np.mean([x,y],axis=1).tolist(),sigma=np.std([x,y],axis=1).tolist(),corr=float(np.corrcoef(x,y)[0,1]),
                nmad=[1.4826*np.median(abs(z-np.median(z))) for z in (x,y)],
                radial=np.quantile(np.hypot(x,y),[.68,.95]).tolist())
report=[];mats={}
gain=pd.read_csv(sky/'paired_gain32.csv.gz',dtype={'band':str})
for pop in ('pair','qso','galaxy'):
    p=v/'raw'/(pop+'.parquet')
    assert hashlib.sha256(p.read_bytes()).hexdigest()==p.with_suffix('.sha').read_text()
    a=pd.read_parquet(p).reset_index(drop=True)
    pc=hp.ang2pix(32,np.pi/2-np.deg2rad(a.dec_deg.to_numpy()),np.deg2rad(a.ra_deg.to_numpy()))
    r=a.r.to_numpy(float)
    table=pd.read_csv(next((sky/pop).glob('*pm.csv.gz')),dtype={'band':str})
    if pop!='pair':table['method']='T'
    for band,t in table.groupby('band'):
        sel=dict(all=np.ones(len(a),bool),**{'16_21p5':(r>16)&(r<21.5),'21':(r>=21)&(r<22),'22':(r>=22)&(r<23),'21_23':(r>=21)&(r<23)})[band]
        sub=t[t.method=='T'].set_index('cell')
        ns=np.bincount(pc[sel],minlength=12288)
        np.testing.assert_array_equal(sub.sort_index().n,ns[ns>=10])
        chosen=set(rng.choice(sub.index,10,replace=False).tolist())
        chosen.update(sub.n.nsmallest(3).index);chosen.update(sub.n.nlargest(3).index)
        chosen.update([sub.index.min(),sub.index.max()])
        if pop=='pair':
            g=gain[gain.band==band].set_index('cell')
            chosen.update([g.G2.idxmin(),g.G2.idxmax()])
            if band in ('16_21p5','21','22'):
                mats[band]={method:hist(*a.loc[sel,cols].to_numpy(float).T) for method,cols in [('X',['xiao_pm_e','xiao_pm_n']),('T',['E','N'])]}
        focus=a.loc[sel&np.isin(pc,list(chosen))].copy()
        focus['pix']=pc[focus.index.to_numpy()]
        worst=0.
        tbl=t.set_index(['cell','method'])
        for c,z in focus.groupby('pix'):
            for k in 'EN':
                q={'T':z[k].to_numpy(float)}
                if pop=='pair':q['X']=z['xiao_pm_'+k.lower()].to_numpy(float)
                common=np.logical_and.reduce([clip(x) for x in q.values()])
                for method,x in q.items():
                    m=np.median(x)
                    val={'median':m,'std':np.sqrt(np.mean((x-x.mean())**2)),'nmad':1.4826*np.median(abs(x-m))}
                    for mode,u in [('clip_',x[clip(x)]),('joint_',x[common])]:
                        if mode=='joint_' and pop!='pair':continue
                        val.update({mode+field:(f(u) if len(u)>=10 else np.nan) for field,f in [('n',len),('median',np.median),('std',np.std)]})
                    for field,w in val.items():
                        actual=tbl.loc[(c,method),field+k]
                        assert np.isclose(actual,w,atol=1e-9,rtol=1e-12,equal_nan=True),(c,k,field,w,actual)
                        worst=max(worst,abs(w-actual))
        assert focus.pix.nunique()==len(chosen)
        report.append(dict(pop=pop,band=band,cells=sorted(map(int,chosen)),max_abs=worst,n=int(sel.sum())))
        print(pop,band,len(chosen),worst)
(sky/'spot.json').write_text(json.dumps(report,allow_nan=False))
(sky/'density.json').write_text(json.dumps(mats,allow_nan=False))
