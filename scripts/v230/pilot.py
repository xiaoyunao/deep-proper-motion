import time,os,sys,json,resource
from pathlib import Path
import pyarrow.parquet as pq
import numpy as np,pandas as pd
from deep_pm.catalogue_v227 import Catalogue
import export_sky as es
b=Path(os.environ["b"]);v=Path(os.environ["v"]);assert os.environ['SLURM_JOB_ID']
cat=Catalogue(b/'v2.27/release.json')
assert cat.signature==es.RELEASE and len(cat.records)==2266
for name in ['base','classified']:
 p=b/('v2.29/attr/'+name+'.parquet')
 print(name,p.stat().st_size,pq.ParquetFile(p).schema_arrow.names)
for file in ['v2.4/joint/assessment/qso/private_final_spectral_pairing','v2.6/private_spectra/incremental_three','v2.6/private_spectra/matterhorn_nominal','v2.28/census/qso']:
 p=b/(file+'.parquet');print(file.split('/')[-1],pq.ParquetFile(p).schema_arrow.names[:105])
keys=sorted(cat.records,key=lambda x:cat.records[x]['n'])
out=[]
for i in np.linspace(0,len(keys)-1,10,dtype=int):
 key=keys[i];start=time.monotonic();p=cat.bound(key);h=time.monotonic()
 frame=pq.read_table(p,columns=es.BASE+'historical_role spec competition reference_used held'.split(),use_threads=False).to_pandas(use_threads=False)
 out.append([len(frame),int((frame.historical_role=='galaxy').sum()),int(frame.spec.sum()),p.stat().st_size,h-start,time.monotonic()-h])
 cat.bound(key)
print('timing',np.array(out).sum(axis=0).tolist(), 'full',sum(m['n'] for m in cat.records.values()),flush=True)
(v/'pilot_cost.json').write_text(json.dumps(out))
