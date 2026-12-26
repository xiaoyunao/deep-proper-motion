"""Precision planning from disclosed aggregate intervals and new group sizes only."""
from pathlib import Path
import numpy as np
import json

root=Path('results/summary')
sealed=json.loads((root/'v219_isolation.json').read_text())
groups=['origin','early','late']
data={'input':sealed['list'],'seed':219,'scales':{}}
rng=np.random.default_rng(219)
for band in [21,22]:
    samples=[]
    for label in ['dev','new','fresh','extra']:
        prev=json.loads((root/f'v218_faint_{label}.json').read_text())['samples']['QSO'][str(band)]['raw']
        # Calibration of the SD of a random group displacement by marginal excess width.
        sigma=np.array(prev['T']['nmad'])
        se=1.253*sigma/np.sqrt(prev['n'])
        x=[]
        for key in groups:
            sd=np.diff(np.array(prev['level_'+key])[1,:,:2],axis=0)[0]/3.92
            x.append(np.sqrt(np.maximum(0,sd**2-se**2)*prev['effective'][key]))
        samples.append(x)
    scale=np.median(samples,axis=0)
    count=sealed['counts']['QSO'][f'{band}-{band+1}']
    z=data['scales'][band]={'group_rms':scale.tolist()}
    for sel,n in [('support',count['n']),('both',count['novel'].get('both',0))]:
        # Independent standard error plus one random-group sensitivity at a time.
        sig=np.array([4.305,4.269]) if band==21 else np.array([6.533,6.463])
        err=1.253*sig/np.sqrt(n)
        adj=np.stack([np.hypot(err,scale[i]/np.sqrt(count[sel][g][1])) for i,g in enumerate(groups)])
        cloud=rng.normal(size=(50000,3,2))*adj
        h=1.96*adj
        z[sel]=dict(n=n,optimistic=(1.96*err).tolist(),half_width=h.tolist(),
                    zero_at_origin=((abs(cloud)+h<=.30).all(2)).mean(0).tolist(),
                    n_ideal=np.ceil((1.96*1.253*sig/.3)**2).tolist())
    print(band,z['both'])
(root/'v219_power.json').write_text(json.dumps(data,indent=2)+'\n')
