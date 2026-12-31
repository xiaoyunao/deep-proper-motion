"""Two-direction astrometry in the parent J2015.5 system. Keep all candidates, not best PM."""
from attr_freeze import *
from v228_reverse import Reverse,sky,S
from scipy.spatial import cKDTree
from deep_pm.catalogue_v227 import Catalogue
from concurrent.futures import ThreadPoolExecutor
import pyarrow.parquet as pq,pyarrow as pa
import time
lim=2*np.sin(.651/S)
cat=Catalogue(b/'v2.27/release.json')
assert cat.signature=='2ff18ee3bab1cd3da56ba26ff2d546a1869c5ac5bed87e5dc3c867b1ca1ecffa'
def angular(f,offset=0):
 q=sky(f.ra.values,f.dec.values)
 if offset:
  t=np.radians(f.ra.values)
  q=q*np.cos(offset/S)+np.sin(offset/S)*np.stack([-np.sin(t),np.cos(t),np.zeros(len(t))],axis=1)
 return q
def scan(name):
 f=pq.ParquetFile(cat.bound(name)).read(columns=cols,use_threads=False).to_pandas(use_threads=False)
 assert len(f)==int(cat.records[name]['n'])
 p=sky(f.ra_deg.values,f.dec_deg.values)
 center=p.mean(axis=0)
 radius=np.max(np.linalg.norm(p-center,axis=1))
 k=cKDTree(p)
 out=[]
 for offset,tr in enumerate(targets):
  q=np.array(tr.query_ball_point(center,radius+lim+1e-10),dtype=int)
  if not len(q):continue
  # Every pair; no cap by count. Exact angles within 1.302 arcsec, including margins.
  ix=k.query_ball_point(tr.data[q],lim,return_sorted=False)
  n=np.fromiter(map(len,ix),int)
  if not n.sum():continue
  g=np.concatenate(ix[n>0])
  ids=np.repeat(q,n);p2=tr.data[ids]
  z=f.iloc[g].reset_index(drop=True)
  z['q']=ids;z['neg']=bool(offset)
  z['d']=2*S*np.arcsin(np.linalg.norm(p[g]-p2,axis=1)/2)
  z['td']=2*S*np.arcsin(np.linalg.norm(sky(z.ra.values,z.dec.values)-p2,axis=1)/2)
  out.append(z)
 return out
if __name__=='__main__':
 start=time.monotonic()
 cols='physical_id ra_deg dec_deg ra dec E N competition spec status nfit runs nights baseline edge pointlike origin'.split()
 pa.set_cpu_count(1);pa.set_io_thread_count(1)
 ref=Reverse(b);targets=[ref.tree,cKDTree(angular(ref.tab,10))]
 print('spectral candidates (including excluded neighbours)',len(ref.tab))
 final=a/'scan';final.mkdir(exist_ok=True)
 records=sorted(cat.records)
 log=[]
 with ThreadPoolExecutor(9) as pool:
  for ix in range(0,len(records),96):
   dest=final/('%04d.parquet'%ix);sig=dest.with_suffix('.json')
   names=records[ix:ix+96]
   if sig.exists():
    m=json.loads(sig.read_bytes())
    assert m['parts']==names and sha(dest)==m['sha'] and m['pin']==cat.signature and m['script']==sha(Path(__file__))
   else:
    data=[df for sets in pool.map(scan,names) for df in sets]
    z=pd.concat(data,ignore_index=True)
    z.to_parquet(dest,index=False,compression='zstd')
    m=dict(parts=names,sha=sha(dest),script=sha(Path(__file__)),pin=cat.signature,rows=len(z),A=sum(int(cat.records[i]['n']) for i in names))
    sig.write_text(json.dumps(m))
    del data,z
   log.append(m)
   print(ix,m['A'],m['rows'],round(time.monotonic()-start,2))
 assert sum(x['A'] for x in log)==262680024
 (a/'scan.json').write_text(json.dumps(log))
