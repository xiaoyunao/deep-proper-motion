"""PScratch. Bounded two-stage probability sample of historical RAW visit contexts. No new source fits."""
from attr_freeze import *
from v228_reverse import S,sky
from deep_pm.production_targets_v27 import registry,owner_cells,indexed_owner
from deep_pm.unified_trial_v27 import CheckedInput
from scipy.spatial import cKDTree
from io import BufferedReader
import multiprocessing as mp
import pyarrow.parquet as pq
from collections import Counter
import time
root=b/'v2.4/joint'; prior=b/'v2.7/main-production/origins'
def choose():
 f=pd.read_parquet(a/'base.parquet',columns='opp band q ra dec quad sdss_runs runs tile'.split())
 f=f[f.opp & f.band.eq(22)].copy()
 buckets=owner_cells(entries,axes)
 f['core']=[indexed_owner(r,d,buckets) for r,d in zip(f.ra,f.dec)]
 f['repeat']=f.runs.fillna(f.sdss_runs).gt(1).astype(float)
 p=f.groupby('core').agg(n=('q','size'),multi=('repeat','mean'),latitude=('dec','mean'))
 p['weight']=p['n']
 p['bytes']=[(Path(reg[x]['source'])/'detections.csv').stat().st_size for x in p.index]
 # Edge distance below uses the true core boundaries.
 print('coverage',len(f),p.n.sum(),len(p),p.n.median(),f.core.isna().sum(),p.bytes.max())
 # Frame strata set before reading any visit. Positive probability for all available cores.
 p['bin']=(p.multi>=.50).astype(int)+2*(p.n>=p.n.median()).astype(int)+4*(p.latitude>=30).astype(int)
 samp=[]
 for key,u0 in p.groupby('bin'):
  count=min(7,len(u0))
  pick=u0.sample(n=count,random_state=229+key).index
  for x in pick:
   u1=f[f.core.eq(x)]
   for quad,k in [('onlyX',22),('none',10),('both',12),('onlyT',6)]:
    h=u1[u1.quad.eq(quad)]
    if not len(h):continue
    z=h.sample(n=min(k,len(h)),random_state=229).copy()
    z['pi1']=count/len(u0);z['pi2']=len(z)/len(h);z['stratum']=key;z['w']=1/(z.pi1*z.pi2)
    z['edge1']=np.minimum.reduce([np.abs(z.ra.to_numpy()-r)*np.cos(np.radians(z.dec.to_numpy())) for r in reg[x]['spec']['ra']]+[np.abs(z.dec.to_numpy()-d) for d in reg[x]['spec']['dec']])*3600<45
    samp.append(z)
 d=pd.concat(samp,ignore_index=True)
 print('sample',d.core.nunique(),len(d),d.groupby('quad').size().to_dict(),p.loc[d.core.unique()].bytes.sum())
 p.to_parquet(a/'trace_plan.parquet')
 d.to_parquet(a/'target.parquet',index=False)
 return d
def one(task):
 core,d=task
 dest=a/'deep'/(hashlib.sha256(core.encode()).hexdigest()[:32]+'.parquet')
 if dest.exists():return pd.read_parquet(dest)
 e=reg[core];src=Path(e['source']);proof=src/'run_manifest.json'
 assert sha(proof)==e['source_receipt_sha256']
 outputs={k:v for h in json.loads(proof.read_bytes())['stages'].values() if h and h[-1]['state']=='completed' for k,v in h[-1]['outputs'].items()}
 data=CheckedInput(src/'detections.csv')
 kept=[];t=cKDTree(sky(d.ra.to_numpy(),d.dec.to_numpy()))
 with BufferedReader(data,buffer_size=2**20) as fd:
  for z in pd.read_csv(fd,usecols=['detection_id','survey','ra_deg','dec_deg','observation_time','exposure_id'],chunksize=100000,low_memory=False):
   z=z.loc[np.isfinite(z.ra_deg+z.dec_deg)].copy()
   r,i=t.query(sky(z.ra_deg.to_numpy(),z.dec_deg.to_numpy()),distance_upper_bound=1./S)
   j=np.flatnonzero(r<=.5/S)
   if len(j):
    g=z.iloc[j].copy();g['q']=d.q.to_numpy()[i[j]];kept.append(g)
 assert data.hash.hexdigest()==outputs['detections.csv']
 marker=json.loads((prior/(core+'.json')).read_bytes())
 f=pd.concat(kept,ignore_index=True) if kept else pd.DataFrame(columns=['detection_id','survey','exposure_id','q'])
 assert f.detection_id.is_unique
 by=dict(zip(f.detection_id,f.q))
 result={q:dict(q=q,sd=0,ns=0,fit_sd=0,fit_ns=0,track_sd=0,track_ns=0,bothfit=0,bothtrack=0,confused=0,mag=0,refusal=0,competition=0,other=0,assigned=0,total=0) for q in d.q}
 for q,r in f.groupby('q'):
  s=result[q]
  s['sd']=r[r.survey=='SDSS'].exposure_id.nunique();s['ns']=r[r.survey=='NSC'].exposure_id.nunique();s['total']=len(r)
 flags={}
 for suffix,cols in [('.parquet',['ids','fit_ids','has_neighbour_competition']),('.ledger.parquet',['ids','reason'])]:
  p=prior/(core+suffix)
  assert sha(p)==marker[p.name]
  for batch in pq.ParquetFile(p).iter_batches(columns=cols,batch_size=2048,use_threads=False):
   for row in batch.to_pylist():
    ids=set(row['ids']).intersection(by)
    if not ids:continue
    if 'reason' in row:
     name=row['reason']
     prop='refusal' if name=='excluded_bad_or_unusable_position' else 'mag' if name=='r_at_least_23_5' else 'confused' if name.startswith(('multiple','ambig','unresolved','compet')) else 'other'
     for q in set(by[z] for z in ids):result[q][prop]=1
     continue
    for q in set(by[z] for z in ids):
     r=result[q];r['competition']|=int(row['has_neighbour_competition'])
     for prefix,allids in [('fit',row['fit_ids']),('track',row['ids'])]:
      keys={k for k in ids.intersection(allids or []) if by[k]==q}
      s=any(k.startswith('SDSS:') for k in keys);n=any(k.startswith('NSC:') for k in keys)
      r[prefix+'_sd']|=int(s);r[prefix+'_ns']|=int(n);r['both'+prefix]|=int(s and n)
      if prefix=='track':r['assigned']+=len(keys)
 r=pd.DataFrame(result.values());r.to_parquet(dest,index=False);return r
if __name__=='__main__':
 entries,axes=registry(root);reg={e['core']:e for e in entries}
 d=pd.read_parquet(a/'target.parquet') if (a/'target.parquet').exists() else choose()
 (a/'deep').mkdir(exist_ok=True)
 with mp.get_context('fork').Pool(7) as pool:
  rows=[]
  for i,z in enumerate(pool.imap_unordered(one,d.groupby('core'))):
   if i%8==0:print('finished cores',i+1,time.monotonic())
   rows.append(z)
 d=d.merge(pd.concat(rows,ignore_index=True),on='q',validate='1:1')
 d.to_parquet(a/'trace.parquet',index=False)
 print(d.groupby('quad')[['total','assigned','fit_sd','fit_ns','bothfit','refusal']].sum())
