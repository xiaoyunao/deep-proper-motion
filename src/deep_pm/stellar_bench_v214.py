"""Matched CPU/GPU kernels, run inside one GPU shared allocation."""
import os,time,resource,subprocess,json,hashlib
from pathlib import Path
import numpy as np
def kernel(a,x,y,w):
    normal=x.transpose(-1,-2)@w@x if a.__name__=='torch' else x.swapaxes(-1,-2)@w@x
    rhs=x.transpose(-1,-2)@w@y if a.__name__=='torch' else x.swapaxes(-1,-2)@w@y
    v=a.linalg.inv(normal.sum(1))
    return v@rhs.sum(1),v
def run():
    assert os.environ['SLURM_JOB_ID']
    import sys
    if 'host' not in sys.argv:import torch
    import pandas as pd
    start=time.monotonic()
    base=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    f=pd.read_parquet(base/'v2.13/private_join.parquet',columns=['sid','observation_time','cx','cy','a0','a1','a2','a3','sigma_east_mas','sigma_north_mas'],filters=[('sample','in',['test','anchor'])])
    read=time.monotonic()
    h=f.groupby('sid').observation_time
    f=f[h.transform('size').between(4,32)&((h.transform('max')-h.transform('min'))>730)].sort_values(['sid','observation_time'])
    i,s=pd.factorize(f.sid)
    b=f.groupby('sid').cumcount().to_numpy()
    t=(f.observation_time.to_numpy()-57206.)/365.25
    y=f[['cx','cy']].to_numpy()-f.groupby('sid')[['cx','cy']].transform('first').to_numpy()
    j=f[['a0','a1','a2','a3']].to_numpy().reshape(-1,2,2)
    v=j@(np.eye(2)*(2500+f[['sigma_east_mas','sigma_north_mas']].to_numpy()[:,None,:]**2))@j.transpose(0,2,1)
    x=np.zeros((len(s),32,2,4))
    x[i,b,0,0]=x[i,b,1,2]=1
    x[i,b,0,1]=x[i,b,1,3]=t
    z=np.zeros(x.shape[:-1]+(1,))
    z[i,b,:,0]=y
    w=np.zeros(x.shape[:-1]+(2,))
    w[i,b]=np.linalg.inv(v)
    ready=time.monotonic()
    ref=kernel(np,x,z,w)
    cpu=time.monotonic()
    if 'host' in sys.argv:
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(4) as pool:
            parts=list(pool.map(lambda a:kernel(np,x[a],z[a],w[a]),np.array_split(np.arange(len(s)),4)))
        done=time.monotonic()
        out=[np.concatenate(v) for v in zip(*parts)]
        diff=[float(np.max(abs(a-b)/np.maximum(abs(a),1))) for a,b in zip(out,ref)]
        info=dict(sources=len(s),rows=len(f),signature=hashlib.sha256(f.sid.to_numpy().tobytes()).hexdigest(),read=read-start,prep=ready-read,cpu=cpu-ready,threads4=done-cpu,wall=done-start,rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,max_error=diff)
        print(info)
        (base/'v2.14/host.json').write_text(json.dumps(info))
        return
    torch.cuda.init()
    go=time.monotonic()
    arrays=[torch.from_numpy(t).cuda() for t in (x,z,w)]
    torch.cuda.synchronize()
    sent=time.monotonic()
    res=kernel(torch,*arrays)
    torch.cuda.synchronize()
    done=time.monotonic()
    util=subprocess.check_output(['nvidia-smi','--query-gpu=utilization.gpu','--format=csv,noheader,nounits'],text=True).strip()
    out=[q.cpu().numpy() for q in res]
    diff=[float(np.max(abs(a-b)/np.maximum(abs(a),1))) for a,b in zip(out,ref)]
    info=dict(sources=len(s),rows=len(f),signature=hashlib.sha256(f.sid.to_numpy().tobytes()).hexdigest(),read=read-start,prep=ready-read,cpu=cpu-ready,init=go-cpu,h2d=sent-go,gpu=done-sent,util_snapshot=util,wall=time.monotonic()-start,rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,device_bytes=torch.cuda.max_memory_allocated(),max_error=diff,median_shift=np.median((out[0]-ref[0])[:,[1,3],0],axis=0).tolist())
    print(info)
    (base/'v2.14/bench.json').write_text(json.dumps(info))
if __name__=='__main__':run()
