"""Cold check from approved public summaries only."""
from pathlib import Path
import numpy as np, pandas as pd, sys,json
assert __debug__
d=Path(sys.argv[1])
def tab(k):return pd.read_csv(d/(k+'.csv.gz'))
r=tab('region')
m=['n','X','T','xok','tok','both','xone','tone','no','plus','minus','net','common','exclusive','delta_ok']
for name in ['region','tile','stage','rows','identity','qmag','run','night','span','support','provenance']:
    t=tab(name)
    if name=='qmag':t['band']=np.floor(t.r0).astype(int)
    assert t.n.eq(t.both+t.xone+t.tone+t.no).all()
    assert t.X.eq(t.xone+t.both).all() and t['T'].eq(t.tone+t.both).all()
    assert t.net.eq(t.tok-t.xok).all() and t.net.eq(t.common+t.exclusive).all()
    assert t.plus.sub(t.minus).eq(t.common).all() and t.onlyTgood.sub(t.onlyXgood).eq(t.exclusive).all()
    assert t.solved.sub(t['tail']).eq(t.net).all()
    for k in ['band','zone']:assert set(t[k])==set(r[k])
    pd.testing.assert_frame_equal(t.groupby(['zone','band'])[m].sum(),r.groupby(['zone','band'])[m].sum())
assert tab('parent').n.sum()==3063257 and tab('parent').query('opp').n.sum()==r.n.sum()==1861221
all22=r[r.band==22].sum(numeric_only=True)
assert list(all22[['n','X','T','xok','tok','both','plus','minus','net']])==[795854,606575,502072,514615,462557,473690,33415,7917,-52058]
h=tab('tile').query("zone=='H' and band==22").groupby('outer').net.sum()
assert len(h)==80 and h.max()<0 and h.sum()==-59021
u=tab('stage').query("quad=='onlyX' and band==22").groupby('first_reason').n.sum()
assert u.to_dict()==dict(NO_HIST=55275,SINGLE_NSC=52347,TWO=19334,SINGLE_SDSS=1028,ZONE=16,A_AMBIG=80,A_LINK=4805)
x=tab('balance')
assert np.array_equal(x.target,np.where(np.minimum(x.H,x.L)>=20,np.minimum(x.H,x.L),0))
t=tab('denominator')
a=t.query("metric=='n' and view.str.startswith('balanced')",engine="python")
for row in a.itertuples():
    col=x[(x.view==row.view)&(x.band==row.band)]
    assert np.isclose(col.target.sum(),row.count) and col[row.region].sum()==row.parent
u=tab('contrast').pivot(index='view',columns='metric',values='C')
v=t.pivot(index=['view','metric'],columns=['region','band'],values='rate')
actual=(v['H',22]-v['L',22]-v['H',21]+v['L',21]).unstack()
np.testing.assert_allclose(u,actual,atol=1e-9)
np.testing.assert_allclose(u.net,u.common+u.exclusive,atol=1e-9)
np.testing.assert_allclose(u.net,u['solved']-u['tail'],atol=1e-9)
np.testing.assert_allclose(u.net,u[['NO_HIST','SINGLE_NSC','SINGLE_SDSS','TWO','ZONE','A_AMBIG','A_LINK','OTHER_RULE','UNKNOWN','onlyTgood','common']].sum(axis=1),atol=1e-9)
r=r.set_index(['zone','band'])
for k in m:
    p=100*r[k]/r.n
    assert np.isclose(u.loc['visible',k],p['H',22]-p['L',22]-p['H',21]+p['L',21])
assert abs(u.loc['visible','net']+24.588568)<1e-6
if (d/'direct.json').exists():
    m=json.loads((d/'direct.json').read_bytes())
    for s in ['sample','side']:
        xx=pd.read_csv(d/('x_'+s+'.csv'))
        assert xx.n.sum()==m['x_sparse']==1731 and xx.accepted.sum()==m['DESI']
print('opportunities verified',h.sum(),all22.net,u.loc['visible','net'],u.loc['balanced_all','net'])
