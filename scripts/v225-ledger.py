"""Slurm parent accounting only. Retain the identifiable evidence in the private run."""
from pathlib import Path
import os,subprocess,json
from collections import Counter
base=Path(os.environ['PSCRATCH'])/'deep-proper-motion'/'v2.25'
os.umask(0o077)
roles={q[0]:[s for s in q[5:] if s.isalpha()] for q in [s.split() for s in (base/'private_jobs.txt').read_text().splitlines()]}
raw=subprocess.check_output(['sacct','-nP','-j',','.join(roles),'-o','jobid,account,qos,elapsedraw,alloctres,state,timelimitraw,restarts,MaxRSS,reqtres,start,end'],text=True)
(base/'private_allocations.txt').write_text(raw)
jobs={}
for row in raw.splitlines():
    j,a,q,t,tres,state,limit,restarts,ram,*_=row.split('|')
    if j in roles:
        gpu=a.endswith('_g')
        info=dict(part.split('=',1) for part in tres.split(',') if '=' in part)
        assert not int(restarts or 0) and state.startswith(('COMPLETED','CANCELLED','FAILED','TIMEOUT','OUT_OF_MEMORY','NODE_FAIL'))
        assert not int(t) or 'billing' in info
        units=int(info.get('billing',0))
        jobs[j]=dict(phase='_'.join(roles[j]),pool='gpu' if gpu else 'cpu',
            state=state.split()[0],seconds=int(t),units=units,charged=units*int(t)/3600/(128 if gpu else 256),
            raw=int(info.get('node',0))*int(t)/3600,physical=int(info.get('cpu',0))*int(t)/7200,
            card=int(info.get('gres/gpu',0))*int(t)/3600,peak_gib=0.)
    elif j.split('.')[0] in jobs and ram:
        z=jobs[j.split('.')[0]]
        if ram[-1] in 'KMGT':
            z['peak_gib']=max(z['peak_gib'],float(ram[:-1])*1024**('KMGT'.index(ram[-1])-2))
assert len(jobs)==len(roles)
out={'allocations':list(jobs.values())}
for k in ('cpu','gpu'):
    out[k]={key:sum(x[key] for x in jobs.values() if x['pool']==k) for key in ['charged','raw','physical','card']}
    print(k,out[k])
parent=json.loads((base.parent/'v2.24/ledger.json').read_text())
out['prior_cpu']=parent['prior_cpu']+parent['cpu']['charged']
out['regular_remaining']=parent['regular_remaining']-4641/3600-out['cpu']['charged']
out['conditional_remaining']=parent['conditional_remaining']
out['reserve_unassigned']=4641/3600
out['open']=0
(base/'ledger.json').write_text(json.dumps(out,indent=2)+'\n')
