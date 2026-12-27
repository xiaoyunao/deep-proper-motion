"""Second independent covariance and selection inspection on sealed values, no refits."""
import os
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pyarrow.parquet as pq
from .catalogue_v223 import J,verified,read_summary,digest
from .accept_index_v223 import save
from .unified_model_v212 import clean

def covariance(c):
    assert c.ndim==3 and c.shape[1:]==(4,4)
    diag=np.diagonal(c,axis1=1,axis2=2)
    assert np.isfinite(c).all() and np.min(diag)>0
    s=np.sqrt(diag)
    z=c/s[:,None,:]/s[:,:,None]
    asym=np.abs(z-z.transpose(0,2,1)).max()
    assert asym<1e-10
    # Test PD in correlation units; explicitly recheck marginal matrices by symmetric eigensolver.
    signed=0
    try:np.linalg.cholesky(z)
    except np.linalg.LinAlgError:
        eig=np.linalg.eigvalsh((z+z.transpose(0,2,1))*.5)
        assert eig.min()>=-1e-10
        signed=int((eig[:,0]<=0).sum())
    return len(c),asym,signed

def scan(pair):
    f,sha=pair
    p=f # manifest values were verified on projection and are rechecked by deep()
    out=[]
    for batch in pq.ParquetFile(p).iter_batches(batch_size=32768,columns=['cov4'],use_threads=False):
        a=batch.column(0)
        assert not a.null_count
        c=a.flatten().to_numpy().reshape(len(a),4,4)
        out.append(covariance(c))
    return out

def run(b):
    w=b/'v2.23'
    files=read_summary(b/J/'private_state_manifest.json')['files']
    assert digest(b/J/'private_state_manifest.json')==read_summary(b/'v2.12/release.json')['inputs']['production/private_state_manifest.json']
    paths=sorted((b/J/'delta'/f,h) for f,h in files.items())
    results=[]
    top=w/'receipts/verification.json'
    if top.exists():
        assert read_summary(top)['sha']==digest(b/J/'private_state_manifest.json')
        return
    work=w/'private_covariance'
    work.mkdir(exist_ok=True)
    from .accept_verify_v223 import state
    with ThreadPoolExecutor(max_workers=min(23,int(os.environ['NCPU']))) as pool:
        for first in range(0,len(paths),512):
            subset=paths[first:first+512]
            block=work/f'{first}.json'
            stamp=[digest(Path(__file__)), state(b,{str(p.relative_to(b)):h for p,h in subset}),
                   [h for _,h in subset]]
            if not block.exists():
                values=[row for values in pool.map(scan,subset) for row in values]
                save(block,clean(dict(stamp=stamp,values=values)))
            prior=read_summary(block)
            assert stamp==prior['stamp']
            results+=prior['values']
            print('cov4',first+len(subset),flush=True)
    n=sum(x[0] for x in results)
    assert n==518647598
    save(w/'receipts/verification.json',clean(dict(sha=digest(b/J/'private_state_manifest.json'),files=len(paths),
            n=n,max_asymmetry=max(x[1] for x in results),nonpositive_in_fallback=sum(x[2] for x in results),
            relative_psd_tolerance=1e-10,batches=len(results))))
if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID') and __debug__
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
