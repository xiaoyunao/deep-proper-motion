"""Observe the geometric opportunities during the sole A pass, with no use of PM values."""
from pathlib import Path
import numpy as np,pandas as pd,threading,json
from scipy.spatial import cKDTree
from deep_pm.catalogue_v226 import sha
S=180*3600/np.pi
def sky(r,d):
 a,b=np.radians(r),np.radians(d)
 return np.stack((np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)),axis=1)
class Reverse:
 def __init__(self,b):
  root=b/'v2.4/joint/assessment/qso'
  p=root/'private_final_spectral_pairing.parquet'
  old=pd.read_parquet(p,columns=['ra','dec','origin','xiao_external'])
  extra=pd.read_parquet(b/'v2.6/private_spectra/matterhorn_nominal.parquet',columns=['ra','dec','prior_nominal_neighbor','isolated_target'])
  extra=extra.loc[~extra.prior_nominal_neighbor].copy()
  extra['origin']='new'
  old['isolated_target']=True
  self.tab=pd.concat((old,extra),ignore_index=True)
  assert self.tab.isolated_target.sum()==3063257
  self.tree=cKDTree(sky(self.tab.ra.values,self.tab.dec.values))
  self.items=[]
  self.lock=threading.Lock()
  self.input=b/'v2.9/adopted/v2.8/adoption/science/private_spectra.parquet'
 def add(self,f):
  d,q=self.tree.query(sky(f.ra_deg.values,f.dec_deg.values),k=2,distance_upper_bound=2*np.sin(.4/S))
  i=np.where(d[:,0]<=2*np.sin(.25/S))[0]
  if not len(i):return
  z=f.iloc[i][['physical_id','spec','layer_b']].copy()
  z['q']=q[i,0]
  z['sep']=2*S*np.arcsin(d[i,0]/2)
  z['margin']=2*S*np.arcsin(np.where(np.isfinite(d[i,1]),d[i,1],2.)/2)-z.sep
  with self.lock:self.items.append(z)
 def save(self,dest):
  a=pd.concat(self.items,ignore_index=True).sort_values(['q','physical_id']).reset_index(drop=True)
  assert a.physical_id.is_unique
  assert sha(self.input)=='a0826c710787ba08618eb81b79b213f38d52d5e6e8c6147284aef6c0de9df41f'
  y=pd.read_parquet(self.input,columns=['external','q','valid','pm_e','pm_n'])
  y=y[y.valid & np.isfinite(y.pm_e+y.pm_n)]
  direct=self.tab.isolated_target.values[a.q]
  a['unique']=direct&(a.margin>.3)&~a.q.duplicated(keep=False)
  a['old_label']=a.q.isin(y.q)
  a['same']=a.physical_id.eq(a.q.map(y.set_index('q').external))
  a['population']=self.tab.origin.values[a.q]
  a['extra']=a.unique&~a.spec&~a.old_label
  p=dest/'private_reverse.parquet'
  a.to_parquet(p,index=False,compression='zstd')
  def counts(t):
   return dict(n=int(len(t)),labels=t.q.nunique(),ambiguous=int((~t.unique).sum()),geometric=int(t.unique.sum()),same=int((t.unique&t.same).sum()),non_spec=int((t.unique&~t.spec).sum()),extra=int(t.extra.sum()),extra_B=int((t.extra&t.layer_b).sum()))
  res=dict(sha=sha(p),position='A frozen J 2015.5',all=counts(a),origin={n:counts(t) for n,t in a.groupby('population') if len(t)>=50})
  (dest/'reverse.json').write_text(json.dumps(res))
