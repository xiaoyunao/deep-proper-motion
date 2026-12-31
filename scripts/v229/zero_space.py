"""Narrow restart of only sky layers plus independent stellar-role check, no full reevaluation."""
import os,hashlib,json
from pathlib import Path
import numpy as np,pandas as pd,healpy as hp
import zero as z
from zero_verify import sha
def main():
    assert os.getenv('SLURM_JOB_ID') and __debug__
    b=Path(os.environ['b']);z.out=Path(os.environ['v'])/'public'
    path=b/'v2.28/census/qso.parquet'
    check=json.loads((z.out/'02_zero_selection_check.json').read_text())
    assert sha(path)==check['census']
    q=z.q=pd.read_parquet(path,columns='physical_id ra_deg dec_deg E N r pointlike passes run runs star'.split())
    p=q.passes.fillna(-1).to_numpy(int)
    mask=pd.read_parquet(b/'v2.23/private_quality_frozen.parquet',columns=['physical_id','xiao_pm_e','xiao_pm_n'],filters=[('spec','=',True),('mode','=','joint_multi_epoch'),('scan_zone','=',3)])
    assert mask.physical_id.is_unique and len(mask)==len(q)==2325668
    x=mask.set_index('physical_id').reindex(q.physical_id)
    z.roles=dict(all=np.ones(len(q),bool),Xcommon=np.isfinite(x.to_numpy(float)).all(axis=1))
    z.C=dict(pointlike=q.pointlike.to_numpy(bool),sky32=hp.ang2pix(32,q.ra_deg.to_numpy(float),q.dec_deg.to_numpy(float),lonlat=True),
        run=pd.factorize(q.run)[0],runs=q.runs.to_numpy(),star=q.star.to_numpy(float))
    z.xy=dict(T=q[['E','N']].to_numpy(float))
    z.arms=dict(B=p==127,noStar=(p>=0)&((p&123)==123),extra=p==123)
    z.bands={str(i):((q.r>=i)&(q.r<i+1)).to_numpy() for i in [21,22]}
    z.space()
    print('Spatial layers rebuilt',flush=True)
if __name__=='__main__':main()
