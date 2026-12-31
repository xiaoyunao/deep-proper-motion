"""Additional release tables from accepted v2.30 field aggregates only. No new fit or selection."""
from pathlib import Path
from statistics import NormalDist
import json,sys
import numpy as np
import pandas as pd

def derive(path):
    s=pd.read_csv(path/'signed.csv.gz',float_precision='round_trip')
    scores=pd.read_csv(path/'scores.csv',float_precision='round_trip')
    curves=[];widths=[]
    # Descriptive curve. Only the registered 68 and 95 percent levels inform the verdict.
    grid=np.unique(np.r_[np.arange(5,100,5),68,99])
    boundary=-2*np.log1p(-grid/100)
    for pop,t in s.groupby('pop'):
        for subset,x in [('primary',t),('comparable',t[t.comparable.eq(1)])]:
            n=len(x)
            if not n:continue
            ids,k,c=np.unique(x.block,return_counts=True,return_inverse=True)
            m=len(c); h=np.eye(m)[k].T
            rng=np.random.default_rng(230)
            bag=rng.multinomial(m,np.full(m,1/m),5000)
            norm=bag/(bag@c)[:,None]
            for which in ['base','plus','arms','upper']:
                dist=x[which+'_D'].values
                inside=(dist[:,None]**2<=boundary).astype(float)
                area=np.mean(x[which+'_area95'])/(-2*np.log(.05))*boundary
                q=np.quantile(norm@(h@inside),[.025,.975],axis=0)
                for j,p in enumerate(grid):
                    curves.append(dict(pop=pop,subset=subset,model=which,fields=n,blocks=m,
                                       nominal_pct=p,count=int(inside[:,j].sum()),rate=inside[:,j].mean(),
                                       lo=q[0,j] if m>1 else np.nan,hi=q[1,j] if m>1 else np.nan,area=area[j]))
            # Resolution in the actual signed geometry. A planning approximation, never a selector.
            for what in ['E','N','delta','plus_inside68','plus_inside95']:
                val=x[what].to_numpy(float)
                dist=norm@(h@val)
                se=np.std(dist,ddof=1) if m>1 else np.nan
                scale=NormalDist().inv_cdf(.975)+NormalDist().inv_cdf(.8)
                widths.append(dict(pop=pop,subset=subset,fields=n,blocks=m,
                                   effective=n*n/np.dot(c,c),metric=what,estimate=val.mean(),
                                   se=se,span95=1.96*se,planning80=scale*se if se>0 else np.nan,
                                   constant=int(np.ptp(val)==0),sparse=int(m<10 or n<30 or x.fold.nunique()<5)))
    c=pd.DataFrame(curves)
    for rec in scores[scores.subset=='primary'].itertuples(index=False):
        t=c[(c['pop']==rec.pop)&(c.subset=='primary')&(c.model=='plus')]
        for p in [68,95]:
            a=t[t.nominal_pct==p].iloc[0]
            assert a['count']==getattr(rec,'plus_inside%d_num'%p)
    return {'coverage.csv':c,'resolution.csv':pd.DataFrame(widths)}

if __name__=='__main__':
    path=Path(sys.argv[1])
    for name,t in derive(path).items():
        if len(sys.argv)>2:
            dest=Path(sys.argv[2]);dest.mkdir(exist_ok=True,parents=True)
            t.to_csv(dest/name,index=False)
        else:
            old=pd.read_csv(path/name,float_precision='round_trip')
            pd.testing.assert_frame_equal(old,t,check_dtype=False,check_exact=False,rtol=2.e-9,atol=2.e-9)
            print('confirmed',name,len(old))
