"""P2b pilot. Read small v228 witnesses from an allocated compute node."""
import os,json,time,resource
from pathlib import Path
import numpy as np
import pandas as pd
from v228_stars import PIN,fields,sha,prediction,KEY,require

def pilot(b):
    folder=b/'v2.28/stellar'
    start=time.monotonic()
    doc=json.loads((folder/'science.json').read_bytes())
    assert doc['baseline_T']==PIN
    for name in ('private_x.parquet','private_historical_ngc.parquet'):
        print(name,(folder/name).stat().st_size,flush=True)
    result={}
    for i,f in enumerate(fields()):
        p=folder/('private_actors_%02d.parquet'%i)
        if i not in [0,5,6,12]:continue
        assert sha(p)==doc['files'][p.name]
        g=pd.read_parquet(p)
        assert g[KEY].is_unique and len(g)>0
        y=g[g.on&g.common].reset_index(drop=True)
        comp=prediction(y,np.ones(len(y))/len(y),f['center'],True)
        j=doc['clusters'][f['name']]['common']
        if 'target' in j:np.testing.assert_allclose(comp['motion'],j['target']['motion'][2],atol=1.e-8)
        result[f['name']]=[len(g),int(g.common.sum()),len(y),int((g.common&g.pointlike).sum()),comp['max_cov_check']]
        if i==6:print('columns',list(g.columns),flush=True)
    rec=dict(cases=result,seconds=time.monotonic()-start,RSS_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    print('GROUPS PILOT',json.dumps(rec),flush=True)

if __name__=='__main__':
    require(__debug__ and os.environ.get('SLURM_JOB_ID'),'compute node')
    pilot(Path(os.environ['b']))
