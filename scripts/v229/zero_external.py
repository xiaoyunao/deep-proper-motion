"""External star residual checks. Independent morphology flag vs restored B, no cuts on motions."""
from pathlib import Path
import os,json
import numpy as np,pandas as pd
import healpy as hp
from zero import describe,compact,ci
import v228_pairs as vp
def test(g,label,sub):
    t=g[['E','N']].to_numpy(float)
    if label=='DR3_apparent':
        assert g.r.lt(21).all()
        truth=g[['TgE','TgN']].to_numpy(float)
        cov=np.stack(g['cov']).reshape(-1,4,4)[:,1::2,1::2]+np.stack(g.Tg).reshape(-1,2,2)
    else:
        truth=g[['truthE','truthN']].to_numpy(float)
        cov=np.stack(g.external).reshape(-1,2,2)+g[['ve','en','en','vn']].to_numpy(float).reshape(-1,2,2)
    z=t-truth; assert np.isfinite(z).all()
    ages=np.select([g.r<21,g.r<22,g.r<23,g.r<23.5],['lt21','21','22','23'],default='other')
    p=g.passes.to_numpy(int);block=hp.ang2pix(8,g.ra_deg.to_numpy(float),g.dec_deg.to_numpy(float),lonlat=True)
    _,codes=np.unique(block,return_inverse=True)
    k=int(max(codes)+1)
    bag=np.random.default_rng(229).multinomial(k,np.full(k,1/k),2000)
    for band in np.unique(ages):
        parent=ages==band
        draws={}
        for tag,sel in [('parent',parent),('B',parent&(p==127)),('noStar',parent&((p&123)==123)),('extra',parent&(p==123))]:
            i=np.flatnonzero(sel)
            key=dict(external=label,cohort=sub,band=band,arm=tag)
            d=dict(key,n=len(i),parent=sum(parent))
            if len(i)>=10:
                a=z[i];c=cov[i];h=codes[i]
                d.update(describe(a));d.update(vp.support(np.bincount(h)))
                d.update({'cover_'+k:v for k,v in compact(vp.coverage(a,c[:,0,0],c[:,1,1],c[:,0,1])).items()})
                d['pointlike']=g.pointlike.iloc[i].sum();d['competition']=g.competition.iloc[i].sum()
                if 'neighbour' in g:d['neighbour_lt2']=g.neighbour.iloc[i].lt(2).sum()
                if d['blocks']>=3:
                    R=np.hypot(*a.T)
                    draws[tag]={k:vp.draw_rank(x,h,bag,pct) for k,pct,x in [('E',.5,a[:,0]),('N',.5,a[:,1]),('p68',.68,R)]}
                    num=bag@np.bincount(h,weights=R>20,minlength=k)
                    denom=bag@np.bincount(h,minlength=k)
                    draws[tag]['frac20']=num/np.where(denom>0,denom,np.nan)
                    for metric,vals in draws[tag].items():intervals.append(dict(key,metric=metric,**ci(vals)))
            rows.append(d)
        if 'noStar' in draws and 'B' in draws:
            for metric,y in draws['noStar'].items():
                intervals.append(dict(key,arm='noStar-B',metric=metric,**ci(y-draws['B'][metric])))
def main():
    global rows,intervals
    assert os.getenv('SLURM_JOB_ID') and __debug__
    b=Path(os.environ['b'])/'v2.28';out=Path(os.environ['v'])/'public'
    g=pd.read_parquet(b/'gaia/private_gaia.parquet');s=pd.read_parquet(b/'stellar/private_stars.parquet')
    assert len(g)==42629 and len(s)==7210
    rows=[];intervals=[]
    test(g,'DR3_apparent','all')
    for key,f in s.groupby('use'):
        if key=='gaia':f=f[f.r.lt(21)]
        if len(f):test(f,key,'all')
        if f.common.sum():test(f[f.common],key,'Xcommon')
    pd.DataFrame(rows).to_csv(out/'02_zero_selection_stars.csv',index=False)
    pd.DataFrame(intervals).to_csv(out/'02_zero_selection_stars_CI.csv',index=False)
    print('stellar checks',len(rows),len(intervals),flush=True)
if __name__=='__main__':main()
