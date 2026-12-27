"""Physical gates in order; independent confirmation cannot nominate a replacement."""
from pathlib import Path
import json,hashlib,numpy as np
S=Path(__file__).resolve().parents[1]/'results/summary'
def file(k):return S/f'v222_{k}.json'
def data(k):return json.loads(file(k).read_text())
def write(k,v):file(k).write_text(json.dumps(v,indent=2,allow_nan=False)+'\n')
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rank(rows,error=False):
    def ok(k):
        r=rows.get(k,{})
        return all(r.get(x,False) for x in ['active','motion','position','secondary']+(['error'] if error else []))
    t10=ok('T10') and rows['T10'].get('saving',False)
    t='T10' if t10 else 'T'
    preferred=[]
    for k in ('Hfree','HGaia'):
        if not ok(k):continue
        limits=rows[k].get('lower',{})
        if all(limits.get(q,-1)>0 for q in ('gal','T',t)):
            preferred.append(k)
    if preferred:return max(preferred,key=lambda k:rows[k]['weakest']),True
    return t, bool(t10 or ok('T'))

def confirm(label,passed,c):
    if not passed or not c or c.get('candidate')!=label:return 'J'
    if not all(c.get(q,False) for q in ['independent','position','error','motion','stellar','representative','active']):return 'J'
    rivals=['J']+(['gal','T'] if label.startswith('H') else [])
    return label if all(c.get('gain',{}).get(k,-1)>0 for k in rivals) and (label!='T10' or c.get('noninferior')) else 'J'

def dev():
    d=data('stats_dev');p=d['pm']
    motion=data('inject_dev')['motion']
    e=data('errors_dev')
    rows={};cal={}
    for j,k in enumerate(d['order']):
        if k=='T01':continue
        q=[p['QSO'+n] for n in ['21','22']]
        m=[a['ci'] for key,a in motion.items() if "'"+k+"'" in key]
        rec=bool(len(m)==6 and all(c and c[0][0]>=.98 and c[1][0]<=1.02 for c in m))
        up={t:[x['risk'+t][1][j] for x in q] for t in ['J','T','gal','T10']}
        base=['J']+(['T'] if k!='T' else [])
        u=np.concatenate([up[t] for t in base])
        lower={t:-up[t][1][2] for t in up}
        sec={}
        for name in ['test','ordinary21','ordinary22']:
            z=p.get(name,{})
            if 'dJ' in z:sec[name]=z['dJ'][0][j][2]
        for b,t in enumerate(q):
            for tag in ['single','weak']:
                s=t['strata'].get(tag,{})
                if 'dJ' in s:sec[tag+str(b)]=s['dT' if k=='T10' else 'dJ'][0][j][2]
        # Unavailable independent support cannot promote a positive decision.
        rows[k]=dict(upper=up,lower=lower,weakest=min(-t[j][2] for t in [q[0]['riskT'][1],q[1]['riskT'][1]]),
            active=all(t['actual'][j]>0 for t in q),motion=rec,secondary=bool(sec and max(sec.values())<=0),harm_lower=sec,
            position=bool(np.all(u[:,:4]<=[.3,.3,3,.5])),error=bool(np.all(u[:,4:]<=3)),saving=False)
        scores=[];change=[];groups=[]
        for b in ['QSO21','QSO22']:
            z=e['sets'][b];scores.append(z['deltaNLL'][j])
            def risk(a,h,name,t):
                return abs(np.array(h[name])[...,j] - t)-abs(np.array(a[name])[...,j]-t) if name=='ellipse' else abs(np.array(h[name][j])-t)-abs(np.array(a[name][j])-t)
            change.append(np.concatenate([risk(z['E0'],z['E1'],c,t) for c,t in [('cov1',68.27),('cov2',95.45),('ellipse',[68,95])]]))
            a,h=e['fields'][b]
            groups.append(list(risk(a,h,'cov1',68.27)) if a and a['n']>=5 else None)
        use=np.mean(scores)<0 and np.max(change)<=0 and all(q and max(q)<=0 for q in groups)
        cal[k]=dict(scores=scores,delta=np.array(change).tolist(),fields=groups,report='E1' if use else 'E0')
    pos=rank(rows)
    write('position',dict(rows={k:{x:y for x,y in v.items() if x!='error'} for k,v in rows.items()},nomination=pos))
    # A changed covariance needs its own paired limits before eligibility.
    for k,c in cal.items():
        if c['report']=='E1':rows[k]['error']=False
    label,eligible=rank(rows,True)
    inputs={k:digest(file(k)) for k in ['stats_dev','dev','pilot','inject_dev','errors_dev','position','census']}
    write('choice',dict(rows=rows,errors=cal,position=pos,candidate=label,eligible=eligible,inputs=inputs,primary='independent C/QSO22',default='J'))
if __name__=='__main__':dev()
