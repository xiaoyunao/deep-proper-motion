"""Read out externally defined HPM and cold query witnesses during the sole full scan."""
import os,json
from pathlib import Path
import numpy as np,pandas as pd
from deep_pm.catalogue_v226 import sha
import v228_catalogue as census
import threading
import argparse
from types import SimpleNamespace
v=Path(os.environ['v']);b=v.parent
hpm=b/'v2.23/private_motion.parquet'
receipt=b/'v2.23/receipts/motion.json'
assert json.loads(receipt.read_bytes())['private_sha']['']==sha(hpm)
idx=pd.Index(pd.read_parquet(hpm,columns=['ground_id']).ground_id.dropna().unique())
assert idx.is_unique
gate=threading.Lock()
hit=[];probe={}
normal=census.reduce_batch
def attached(f,*a,**kw):
 if rev is not None:rev.add(f)
 inds=idx.get_indexer(f.physical_id)>=0
 parts=['physical_id','E','N','pm_e','pm_n','nights','runs','status','layer_b','nfit','pointlike','competition','r','component','baseline','key_id','ra','dec','partition','owner_cell','actual_cell']
 hp=f.loc[inds,parts].copy() if inds.any() else None
 tags={'negative':f.key_id<0,'moved':f.owner_cell!=f.actual_cell,'lowRA':f.ra<.02,'highRA':f.ra>359.98,
       'single':f.runs==1,'multiple':f.runs>1,'full':f.status=='processed','partial':f.status=='partial','none':f.status=='no_local'}
 for x in np.unique(f.component):tags['component'+str(x)]=f.component==x
 with gate:
  if hp is not None:hit.append(hp)
  for name,m in tags.items():
   if name in probe and probe[name][0]<f.partition.iat[0]:continue
   s=np.flatnonzero(m)[:1]
   if len(s):
    j=int(s[0]);k=(f.partition.iat[j],int(f.index[j]),str(f.physical_id.iat[j]))
    if name not in probe or k<probe[name]:probe[name]=k
 return normal(f,*a,**kw)
if __name__=='__main__':
 args=argparse.ArgumentParser()
 args.add_argument('directory')
 args.add_argument('--workers',type=int,default=14)
 args.add_argument('--pilot',type=int)
 opts=args.parse_args()
 dest=v/opts.directory
 from v228_reverse import Reverse
 rev=Reverse(b) if not opts.pilot else None
 census.reduce_batch=attached
 census.run(SimpleNamespace(out=dest,entry=b/'v2.27/release.json',pilot=opts.pilot,workers=opts.workers,batch_size=131072,raster=True,roles_root=None))
 (dest/'private_cold.json').write_text(json.dumps(probe))
 if hit:
  f=pd.concat(hit,ignore_index=True)
  assert f.physical_id.is_unique
  f.to_parquet(dest/'private_hpm.parquet',compression='zstd',index=False)
  print('hpm links',len(f),'cold witnesses',list(probe))

 if rev is not None:rev.save(dest)
