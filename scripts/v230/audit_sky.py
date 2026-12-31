"""Only public data. Pair joins, support thresholds, gain signs and histograms."""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd
assert __debug__
root=Path(sys.argv[1])/'sky'
def read(f):
    return pd.read_csv(root/(f+'.csv.gz'),dtype={'band':str})
g=read('paired_gain32')
s=read('regional')
grid=read('grid')
assert len(grid)==12288
assert np.isclose(grid.opportunity_multi.sum(),12779.814,atol=.001)
g=g.merge(grid[['cell','zone','opportunity']],on='cell',validate='m:1')
a=read('pair/paired_sky32_pm')
key=['band','cell']
pair=a[a.method=='X'].merge(a[a.method=='T'],on=key,suffixes=('_x','_t'),validate='1:1')
assert (pair.n_x==pair.n_t).all()
assert len(pair)==len(g)
f=g.merge(pair,on=key,validate='1:1')
def check(x,y):
    np.testing.assert_allclose(x,y,atol=1e-9,rtol=1e-9,equal_nan=True)
for k in 'EN':
    for field,gain in [('std','Gsigma'),('nmad','GNMAD'),('joint_std','Gjoint')]:
        x,t=f[field+k+'_x'],f[field+k+'_t']
        check(f[gain+'_'+k],x-t)
        check(f[gain+'_pct_'+k],100*(1-t/x.where(x!=0)))
    check(f['Gm_'+k],abs(f['median'+k+'_x'])-abs(f['median'+k+'_t']))
check(f.G2,np.hypot(f.medianE_x,f.medianN_x)-np.hypot(f.medianE_t,f.medianN_t))
for tag,path in [('pair','pair/paired_sky32_pm'),('qso','qso/sky32_pm'),('galaxy','galaxy/sky32_pm')]:
    tab=read(path)
    if tag=='pair':tab=tab[tab.method=='T']
    for band,u in tab.groupby('band'):
        check(grid.cell.map(u.set_index('cell').n),grid[tag+'_'+band])
for row in s[(s.weight=='cell')&s.metric.isin(['G2','Gsigma_E','Gsigma_N','all3'])].itertuples():
    zones={'all':'HLS','N':'HL'}.get(row.zone,row.zone)
    h=g[g.zone.isin(list(zones))&(g.n>=row.min_n)&(g.band==row.band)]
    u=h[['G2','Gsigma_E','Gsigma_N']].min(axis=1) if row.metric=='all3' else h[row.metric]
    assert row.better==(u>0).sum() and row.worse==(u<0).sum() and row.tie==(u==0).sum()
check(s.better+s.tie+s.worse,s.total)
check(s.fraction,s.better/s.total)
for band,t in json.loads((root/'density.json').read_bytes()).items():
    for method,q in t.items():
        assert sum(q['overflow'])+np.maximum(0,q['matrix']).sum()+q['hidden']==q['n']
        for j in range(2):assert np.maximum(0,q['margins'][j]).sum()+q['marginal_hidden'][j]+q['marginal_outside'][j]==q['n']
print('sky audit',len(g),len(s),sum(len(r['cells']) for r in json.loads((root/'spot.json').read_bytes())))
