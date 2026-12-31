import json,os,sys,time,hashlib,resource
import numpy as np,pyarrow.parquet as pq,pandas as pd
from pathlib import Path
from deep_pm.catalogue_v226 import sha
b=Path(os.environ['b']);v=b/'v2.29';u=b/'v2.28'
a=Path(os.environ['DPM_ARCHIVE'])
assert os.environ['SLURM_JOB_ID'] and __debug__
assert sha(a/'v2.27/release.json')==sha(b/'v2.27/release.json')=='2ff18ee3bab1cd3da56ba26ff2d546a1869c5ac5bed87e5dc3c867b1ca1ecffa'
print(json.loads((b/'v2.23/release.json').read_text()).keys())
d=json.loads((b/'v2.27/release.json').read_bytes())
p=b/'v2.27'/next(iter(d['parts'].values()))['path']
for f in ['v2.4/joint/assessment/qso/private_final_spectral_pairing','v2.6/private_spectra/incremental_three','v2.9/adopted/v2.8/adoption/science/private_spectra','v2.12/private_confirm','v2.23/private_quality_frozen','v2.28/census/private_reverse','v2.28/census/qso',p]:
 t=p if f==p else b/(f+'.parquet')
 z=pq.ParquetFile(t)
 print(t.name,z.metadata.num_rows,','.join(z.schema_arrow.names))
for f in [p,u/'census/qso.parquet']:
 t=time.time();c=pd.read_parquet(f,columns=['ra_deg','dec_deg','physical_id','E','N','r','runs','status','pointlike'])
 print('MIX',len(c),c.r.lt(21).sum(),c.r.ge(22).sum(),c.runs.eq(1).sum(),c.status.value_counts().to_dict(),time.time()-t)
print('rss',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
