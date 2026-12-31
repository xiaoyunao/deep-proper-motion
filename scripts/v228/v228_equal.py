"""Descriptive equal-retention check. Keep primary common-ID endpoints unchanged.

Within spectral source, fixed RING8 and external quarter-magnitude, use all
rows for each product, fractional retention to the smaller marginal count.
Both estimators have the same total and mix, not necessarily the same identities.
"""
import os,sys,json
from pathlib import Path
import pandas as pd
import numpy as np
import healpy as hp
from test_v228_pairs import footprint,sha,native
v=Path(os.environ['v'])
b=v.parent
assert __debug__ and os.getenv('SLURM_JOB_ID')
p=json.loads((v/'paired_audit.json').read_bytes())
def verified(name,path,cols):
    assert sha(path)==p['hashes'][name]
    return pd.read_parquet(path,columns=cols.split())
sel='ra dec reference_r xiao_pm_e xiao_pm_n'
old=verified('old',b/'v2.4/joint/assessment/qso/private_final_spectral_pairing.parquet',sel+' origin')
old['q']=np.arange(len(old))
new=verified('extra',b/'v2.6/private_spectra/incremental_three.parquet',sel+' q ZWARN')
new['origin']='increment'
s=pd.concat([old,new],ignore_index=True)
del old,new
ad=verified('spectra',b/'v2.9/adopted/v2.8/adoption/science/private_spectra.parquet','q external valid pm_e pm_n')
j=ad.loc[ad.valid&np.isfinite(ad.pm_e+ad.pm_n),['q','external']]
a=verified('current',v/'census/qso.parquet','physical_id E N pm_e pm_n passes runs')
m=a.merge(j,left_on='physical_id',right_on='external',validate='1:1')
assert len(m)==2325668
idx=pd.Index(s.q).get_indexer(m.q)
assert idx.min()>=0 and s.q.is_unique
where,area,grid=footprint(s,v/'area')
common=(where&11)==11
x=np.hypot(s.xiao_pm_e.values,s.xiao_pm_n.values)
t=np.full(len(s),np.nan)
t[idx]=np.hypot(m.E.values,m.N.values)
ok1=np.isfinite(x)
ok2=np.isfinite(t)
ref=p['raw']['opportunity']['all']['common']
assert (common&ok1&ok2).sum()==ref['both']
assert (common&ok1&~ok2).sum()==ref['only_X']
assert (common&~ok1&ok2).sum()==ref['only_T']
r=s.reference_r.values
tile=hp.ang2pix(8,s.ra.values,s.dec.values,lonlat=True)
key=tile*1024+pd.factorize(s.origin)[0]*128+np.floor(4*(np.clip(np.nan_to_num(r),16,23.5)-16)).astype(int)
def summarize(z,ix,w):
    arr=z[ix];ixsort=np.argsort(arr);wt=w[ixsort];y=arr[ixsort]
    assert np.isfinite(y).all() and (wt>0).all()
    return dict(n=len(y),mass=wt.sum(),effective=wt.sum()**2/(wt@wt),
                p68=y[np.searchsorted(wt.cumsum(),.68*wt.sum())],tail20=wt[y>20].sum()/wt.sum())
def result(mask):
    cx=np.bincount(key[mask&ok1],minlength=key.max()+1)
    ct=np.bincount(key[mask&ok2],minlength=len(cx))
    target=np.minimum(cx,ct)
    out=dict(n=mask.sum(),cells=np.sum(target>0),mass=target.sum(),blocks=len(np.unique(tile[mask&(target[key]>0)])))
    if target.sum()<30:return out
    for k,data,eligible,hist in [('X',x,ok1,cx),('T',t,ok2,ct)]:
        i=mask&eligible
        w=target[key[i]]/hist[key[i]]
        keep=w>0
        out[k]=dict(native=summarize(data,i,np.ones(i.sum())),equal=summarize(data,np.flatnonzero(i)[keep],w[keep]),
                    same=summarize(data,mask&ok1&ok2,np.ones((mask&ok1&ok2).sum())))
        assert abs(out[k]['equal']['mass']-target.sum())<1.e-4
    return out
d=dict(release=p['hashes']['current'],area=area,grid=grid,script=sha(Path(__file__)),targets={})
for k,quality in [('all',np.ones(len(s),bool)),('increment_ZWARN0',s.ZWARN.eq(0).values)]:
    d['targets'][k]={str(lo):result(quality&common&(r>=lo)&(r<hi)) for lo,hi in [(16,21),(21,22),(22,23),(23,23.5)]}
pr=v/'census/private_reverse.parquet'
assert sha(pr)==json.loads((v/'census/reverse.json').read_bytes())['sha']
more=pd.read_parquet(pr,columns=['q','extra','sep','population','physical_id','layer_b'])
extras=more[more.extra]
assert extras.q.is_unique and not extras.q.isin(j.q).any()
ir=pd.Index(s.q).get_indexer(extras.q)
assert ir.min()>=0
d['reverse_extra']=dict(n=len(ir),unselected_B=int((~extras.layer_b).sum()),X=ok1[ir].sum(),in_mask=common[ir].sum(),
                        in_archive=extras.q.isin(ad.q).sum(),sep_arcsec=np.quantile(extras.sep,[.5,.9,.99]),within02=(extras.sep<.2).sum())
print('equal retention',d['reverse_extra'])
with (v/'equal.json').open('x') as h:json.dump(native(d),h,allow_nan=False)
