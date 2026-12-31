"""Fresh interpreter. Only use archived signed files and the archived reader.
Call with python -IBu v228_cold.py /canonical/private/root. No PScratch dependencies.
"""
import json,sys,os,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
base=Path(sys.argv[1]).resolve(strict=True)
root=base/'v2.27'
kit=base/'recovery-8e67c0a'
assert sys.flags.isolated and sys.flags.dont_write_bytecode and __debug__
def readonly(event,args):
    if event!='open' or not isinstance(args[0],(str,bytes)):return
    s=os.path.realpath(os.fsdecode(args[0]))
    if s.startswith('/pscratch/') or ('deep-proper-motion/' in s and not s.startswith(str(base)+'/')):
        raise RuntimeError('attempt to access original')
sys.addaudithook(readonly)
sys.path.insert(0,str(kit/'reader'))
from deep_pm.catalogue_v227 import Catalogue,group,sha
manifest=json.loads((kit/'manifest.json').read_bytes())
for rel,(size,sig) in manifest['files'].items():
 p=kit/rel
 assert p.resolve()==p and p.stat().st_size==size and sha(p)==sig
assert manifest['commit']=='8e67c0a38c54f3f1cf2de026bb2ad79e05830727'
cat=Catalogue(root/'release.json')
assert cat.signature=='2ff18ee3bab1cd3da56ba26ff2d546a1869c5ac5bed87e5dc3c867b1ca1ecffa'
responses=['E','N','pmra','pmdec','ve','vn','en','cov','response']
ids=json.loads((kit/'tests/private_cold.json').read_bytes())
ng=pd.read_parquet(kit/'tests/ngc.parquet')
names=[v[2] for v in ids.values()]
absent=hashlib.sha256(b'v228-unassigned-negative-control').hexdigest()
cols=['physical_id','key_id','status','ra','dec','component','runs','actual_cell','owner_cell',*responses]
indexed=cat.query(physical_id=names+[absent],columns=cols).set_index('physical_id')
assert indexed.loc[absent].status=='not_processed'
for tag,(part,_,ident) in ids.items():
 p=cat.bound(part)
 raw=pq.read_table(p,columns=cols,filters=[('physical_id','=',ident)]).to_pandas()
 assert len(raw)==1
 for k in responses:np.testing.assert_array_equal(raw[k].iat[0],indexed.loc[ident,k])
 if tag=='negative':assert raw.key_id.iat[0]<0
 if tag=='moved':assert raw.actual_cell.iat[0]!=raw.owner_cell.iat[0]
 c=np.asarray(raw['cov'].iat[0]).reshape(4,4)
 assert min(np.linalg.eigvalsh(c))>0 and len(raw.response.iat[0])==192
 if tag in ('lowRA','highRA'):
  d=raw.dec.iat[0]
  seq=cat.query(bounds=(359.97,.03,max(-90,d-.01),min(90,d+.01)),columns=cols)
  assert ident in set(seq.physical_id)
assert set(['single','multiple','negative','moved','lowRA','highRA','none','full','partial'])<=set(ids)
assert indexed.component.nunique()==4
ng=ng[ng.status.eq('processed')&ng.on].copy()
g=cat.query(physical_id=ng.physical_id.values,columns=cols)
assert len(g)==len(ng) and g.status.eq('processed').all()
np.testing.assert_array_equal(ng.physical_id,g.physical_id)
for col in ['ra','dec','E','N','cov','response']:
 np.testing.assert_array_equal(np.stack(ng[col]),np.stack(g[col]))
w=ng.faint.to_numpy(float)
w=w/w.sum()-(1-w)/(1-w).sum()
z=group(g,w)
q=np.array(g[['E','N']])
da=np.stack(g.response).astype('float64').reshape(-1,48,4)[:,:,1::2]
da-=da.mean(axis=1,keepdims=True)
sig=sum((w[i]**2)*(np.array(c).reshape(4,4)[1::2,1::2]-np.cov(da[i].T)) for i,c in enumerate(g['cov']))
sig+=np.cov(np.sum(w[:,None,None]*da,axis=0).T)
np.testing.assert_allclose(z['full'],sig,rtol=1.e-9,atol=1.e-10)
np.testing.assert_allclose(z['motion'],np.sum(w[:,None]*q,axis=0),atol=1.e-11)
print(json.dumps(dict(cold=True,entry=cat.signature,bundle=sha(kit/'manifest.json'),witnesses=sorted(ids),partitions=len(cat.checked),
 files=len(manifest['files']),mean_delta=z['motion'].tolist(),error=z['se'].tolist(),cov_max=float(np.max(abs(z['full']-sig))),members=len(g))))
