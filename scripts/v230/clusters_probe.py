"""Inspect frozen memberships and the independent offset annulus, without reading PM."""
import os, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import groups as g

def run():
    assert os.getenv('SLURM_JOB_ID') and __debug__
    from deep_pm.stellar_cluster_v216 import _phot, _regions, CMD_SHA
    b=g.PS
    p,file=_phot(b)
    print('ngc phot',len(p),g.sha(file.parent/'sample_registration.json')==CMD_SHA,
          p[(p.cmd_v20)&p.radius.between(.330,np.sqrt(.330**2+.210**2-.075**2),inclusive='left')].shape)
    files=[b/'v2.12/production/delta'/(s+'.parquet') for s in _regions(b)['cores']]
    print('ngc delta',len(files),sum(x.stat().st_size for x in files))
    p=b/'v2.29/groups/ngc_visits.parquet'
    print('v229 visits',p.exists())
    for i,f in enumerate(g.fields()):
        if i not in (2,6,8,10): continue
        path=g.CACHE/('private_cut_%02d.parquet'%i)
        p=pq.ParquetFile(path)
        if i==2: print('schema',p.schema_arrow.names)
        a=p.read(columns=['partition','ra_deg','dec_deg','component','run']).to_pandas()
        r=g.distance(a.ra_deg,a.dec_deg,f['center'])/f['radius']
        print(i,len(a),a.partition.nunique(),a.component.nunique(),a.run.nunique(),path.stat().st_size,int(((r>=1.2)&(r<np.sqrt(2.43))).sum()))
    for p in [b/'v2.28/gaia/private_gaia.parquet', b/'v2.28/census/qso.parquet',b/'v2.29/fields/panel.parquet']:
        print(p.name,pq.ParquetFile(p).schema_arrow.names if p.exists() else 'absent')
if __name__=='__main__':run()
