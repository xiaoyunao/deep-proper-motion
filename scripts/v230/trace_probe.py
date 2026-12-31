"""Read metadata only in a scheduled task, never emit identities."""
import os,json
from pathlib import Path
import pyarrow.parquet as pq
import pandas as pd
from deep_pm.production_targets_v27 import registry
from deep_pm.unified_selection_v27 import physical_row,photoobj_path
from deep_pm.chromatic_visits_v29 import SDSS
from astropy.io import fits
b=Path(os.environ['b']);a=b/'v2.29/attr'
assert os.environ['SLURM_JOB_ID']
for n in ['early','classified','base']:
 print(n,pq.ParquetFile(a/(n+'.parquet')).schema_arrow.names)
z=pd.read_parquet(a/'early.parquet')
z=z[(z.quad=='onlyX')&(z.first_reason=='SINGLE_NSC')]
print(z.groupby('cause').agg(n=('q','size'),m=('nmeas','sum')))
reg={e['core']:e for e in registry(b/'v2.4/joint')[0]}
g=z[z.nmeas.gt(0)].iloc[0];c=g.core
src=Path(reg[c]['source'])
print('entry',list(reg[c]))
print('manifest',list(json.loads((src/'run_manifest.json').read_bytes())))
print('src files',[p.suffix+':'+p.name if not any(a.isnumeric() for a in p.name) else p.suffix for p in src.iterdir()][:40])
for n in ['sdss','nsc','detections','chips','exposures']:
 p=src/(n+'.csv')
 if p.exists():print(n,p.open().readline().strip())
p=b/'v2.7/main-production/origins'/(c+'.parquet')
print('prior',pq.ParquetFile(p).schema_arrow.names)
row=pd.read_parquet(p,columns=['physical_id','ids'],filters=[('physical_id','=',g.external)])
r,cam,f,i=next(physical_row(i) for i in row.ids.iloc[0] if i.startswith('SDSS:'))
with fits.open(photoobj_path(SDSS,(r,301,cam,f))) as hdul:
 print('native',[(x.name,x.format,x.unit) for x in hdul[1].columns if any(s in x.name.lower() for s in ('offset','tai','rowc','ref','flag','modelmag'))])
