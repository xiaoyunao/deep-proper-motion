"""Slurm parent accounting only. Retain the identifiable evidence in the private run."""
from pathlib import Path
import os,subprocess,json
from collections import Counter
base=Path(os.environ['PSCRATCH'])/'deep-proper-motion'/'v2.27'
os.umask(0o077)
roles={q[0]:[s for s in q[5:] if s.isalnum()] for q in [s.split() for s in (base/'private_jobs.txt').read_text().splitlines()]}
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
parent=json.loads((base.parent/'v2.26/ledger.json').read_text())
out['prior_cpu']=parent['prior_cpu']+parent['cpu']['charged']
out['regular_spent']=sum(jobs[i]['charged'] for i in roles if jobs[i]['phase'].split('_')[0] in ('split','count','pilot','produce'))
out['additional_authorized']=50
out['additional_spent']=out['cpu']['charged']-out['regular_spent']
out['additional_remaining']=50.-out['additional_spent']
out['regular_remaining']=parent['regular_remaining']-out['regular_spent']
out['conditional_remaining']=parent['conditional_remaining']
out['reserve_unassigned']=0.
out['open']=0
out['cap']=float((base/'wide.cap').read_text())
out['original_cap']=float((base/'cap').read_text())
out['delivery_hold']=.15*out['cap']
out['limit_free']=out['cap']-out['cpu']['charged']
out['expansion_free']=max(0,.85*out['cap']-out['cpu']['charged'])
assert out['limit_free']>=0 and out['regular_remaining']>=2
for i,z in jobs.items():
    f=base/(i+'.space')
    z['limit_min'],z['cores']=map(int,next(r.split()[3:5] for r in (base/'private_jobs.txt').read_text().splitlines() if r.split()[0]==i))
    z['bound']=z['limit_min']*z['cores']/7680
    z['excess_seconds']=max(0,z['seconds']-60*z['limit_min'])
    obs=[tuple(map(int,r.split()[1:3])) for r in f.read_text().splitlines() if len(r.split())==3] if f.exists() else []
    z['peak_kib']=max((a for a,b in obs),default=0)
    z['peak_items']=max((b for a,b in obs),default=0)
    if (base/(i+'.source')).exists():
        import hashlib
        z['source']=hashlib.sha256((base/(i+'.source')).read_bytes()).hexdigest()
prod={}
for d in sorted((base/'products').glob('*/complete.json')):
    item=json.loads(d.read_text())
    files=list(d.parent.rglob('*'))
    prod[d.parent.name]=dict(order=list(jobs).index(item['allocation']),assignment=jobs[item['allocation']]['phase'],items=len(files)+1,
        bytes=sum(t.stat().st_size for t in files if t.is_file()),timing=item['times']['write'][0])
out['sizes']=prod
out['at_kib']=int(subprocess.check_output(['du','-sk',str(base)]).split()[0])
out['items']=len(subprocess.check_output(['find',str(base)]).splitlines())
out['peak_kib']=max([out['at_kib']]+[a['peak_kib'] for a in out['allocations']])
out['peak_items']=max([out['items']]+[a['peak_items'] for a in out['allocations']])
assert out['peak_kib']<1.6*1024**3 and out['peak_items']<=100000
for target in [base/'ledger.json',base/'public/ledger.json']:
    tmp=target.with_suffix('.tmp')
    tmp.write_text(json.dumps(out,indent=2)+'\n')
    tmp.replace(target)
print('Ledger',out['limit_free'],out['peak_kib'],out['items'])
