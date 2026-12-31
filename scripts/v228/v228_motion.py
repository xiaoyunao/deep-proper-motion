"""Externally selected high-motion recovery, conditional on v2.23's archived winner."""
import numpy as np,pandas as pd,os,json
from pathlib import Path
from deep_pm.catalogue_v226 import sha
b=Path(os.environ['b']);v=b/'v2.28'
p=b/'v2.23/private_motion.parquet'
assert sha(p)=='211a925d30203fa90353fbc5577e39833510a0df17f84c69c66b9fa709ded7f3'
old=pd.read_parquet(p)
held=pd.read_parquet(b/'v2.9/adopted/v2.8/adoption/science/private_held_dr3.parquet')
h=held[held.stage.eq('adopted')].set_index('physical_id').loc[old.index]
assert h.index.is_unique and (h.ground_id.fillna('')==old.ground_id.fillna('')).all()
a=pd.read_parquet(v/'census/private_hpm.parquet').set_index('physical_id')
t=a.reindex(old.ground_id)
t.index=h.index
ok=old.reason.isin(['vector','quality_exit','recommended'])&t.E.notna()
j=np.hypot(h.pm_e-t.pm_e,h.pm_n-t.pm_n)
x=np.hypot(h.pm_e-t.E,h.pm_n-t.N)
assert np.allclose(j.loc[ok],old.error.loc[ok],atol=1e-6)
def subset(m):
 ix=ok&m;good=ix&(x<=old.tolerance)
 def p(z):return float(z[ix].quantile(.68)) if ix.sum()>=10 else None
 return dict(total=int(m.sum()),in_A=int((m&t.E.notna()).sum()),structure_A=int(ix.sum()),
   old_J=int((m&old.pass_J).sum()),meet_J=int((ix&old.pass_J).sum()),T=int(good.sum()),
   T_B=int((good&t.layer_b.eq(True)).sum()),B=int((ix&t.layer_b.eq(True)).sum()),J68=p(j),T68=p(x),ambiguous=int((m&old.reason.eq('tie')).sum()))
result={}
for label,mask in [('total',h.speed>=0),('searchable',old.opportunity),('native',old.native)]:
 result[label]={'all':subset(mask)}
 for l,r in [(50,100),(100,300),(300,1000),(1000,2000.0001)]:
  result[label][str(l)]=subset(mask&(h.speed>=l)&(h.speed<r))
assert result['total']['all']['total']==402911 and result['searchable']['all']['old_J']==220035
print(result['searchable']['all'])
with (v/'motion.json').open('x') as f:json.dump(result,f,indent=2,allow_nan=False)
