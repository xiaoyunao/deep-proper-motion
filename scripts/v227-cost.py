"""Costed, mutually exclusive scenarios. No prices assume access to sealed production funds."""
from pathlib import Path
import sys,json
import numpy as np
from collections import Counter

base=Path(__file__).resolve().parents[1]/'results/summary'
def read(tag):
    return json.loads((base/('v227_'+tag+'.json')).read_bytes())

def project():
    d,s,p=read('ledger'),read('production'),read('parent')
    audit=read('audit') if (base/'v227_audit.json').exists() else {}
    assert not audit or audit['signature']==s['signature']
    units=d['sizes']
    n=Counter()
    rows=[]
    offset=0
    for b in s['batches']:
        code=next(iter(b['parts'])).split('-')[0]
        item=units[code]
        line=b['parts'].values()
        sub=Counter({k:sum(a[k] for a in line) for k in ('n','visits','b','c','bytes','early','amended','single','moved','boundary')})
        for a in line:sub.update(a['states'])
        sub.update(cells=len(b['cells']),parts=len(line),disk=item['bytes'],items=item['items'],cold=b['knots']['cold'],hot=b['knots']['hot'])
        n.update(sub)
        t=[b['times'][k][0] for k in ('start','roster','raw','grid','write')]
        timing=np.diff(t).tolist()
        offset+=sub['cells']
        assert sub['n']==b['n']
        a=audit.get('batches',{}).get(code,{})
        rows.append(dict(batch=code,allocation=item.get('order'),**sub,**a,
                input_bytes=b['read'],stages=timing,readback=sum(r['readback'] for r in line),
                phase=item['assignment'],seconds=t[-1],peak_parent=max(r[1] for r in b['times'].values())))
    assert s['n']==n['n']
    parallel=[j for j in d['allocations'] if j['phase'].startswith(('produce','pilot','wide_'))]
    paid=sum(a['charged'] for a in parallel)
    elapsed=sum(a['seconds'] for a in parallel)
    free=d['expansion_free']
    assert n['n'] and elapsed and n['cold']
    out=dict(signature=s['signature'],totals=dict(n),rows=rows,paid=paid,seconds=elapsed,
         production_free=free,all_free=d['limit_free'],storage_free=1.6*1024-d['peak_kib']/2**20,
         per_million=1.e6*paid/n['n'],per_10Mvisits=1.e7*paid/n['visits'],per_Mcold=1.e6*paid/n['cold'],
         catalogue_per_source=n['bytes']/n['n'],aux_per_visit=(n['disk']-n['bytes'])/n['visits'],
         estimate='alternative scenarios, not additive; extrapolation, not confidence limits')
    # Already paid retries are included. Upper cost also allows for sparse reads and a first cold setup per new component.
    charges=[a for a in parallel if a['state']=='COMPLETED' and a['phase'].startswith(('produce','wide_'))]
    unit=[]
    for a in charges:
        batch=[r for r in rows if r['allocation']==d['allocations'].index(a)]
        if sum(r['visits'] for r in batch)>5e6:
            unit.append(a['charged']/sum(r['visits'] for r in batch))
    if not unit:unit=[paid/n['visits']]
    # Cost against two separate drivers. Sparse B/C still require reading native blocks across the full footprint.
    out['scenarios']={}
    for layer,field,exclude in [('A','n',[]),('B','b',['A-B']),('C','c',['A-B','B-C'])]:
        which=[g for g in p['layers'] if g['tier'] not in exclude]
        components=[]
        for k in range(4):
            comp=[g for g in which if g['component']==k]
            done=sum(r[field] for r in rows if r.get('component',0)==k)
            seen=sum(r.get('visits' if field=='n' else field+'_visits',0) for r in rows if r.get('component',0)==k)
            components.append([k,int(sum(q['n'] for q in comp))-done,int(sum(q['visits'] for q in comp))-seen])
        left=sum(q[1] for q in components)
        count=sum(q[2] for q in components)
        rate_source=out['per_million']*left/1.e6
        rate_visits=paid*count/n['visits']
        disk=left*out['catalogue_per_source']/2**30
        aux=count*out['aux_per_visit']/2**30
        # Ten percent low-side compression; +30% high-side, plus temporary space and one copy separately.
        space=[.9*(disk+aux),1.3*(disk+aux)+2.]
        high=max(rate_visits,rate_source,max(unit)*count)*1.45
        if layer!='A':
            high+=out['per_million']*(262680024-n['n']-left)/1e6*sum(a['stages'][1] for a in rows)/elapsed
        if left:high+=3*parallel[0]['charged']
        else:
            assert count==0
            space=[0.,0.];high=0.
        cpu=[min(min(unit)*count,rate_source,rate_visits)*.85,high]
        out['scenarios'][layer]=dict(remaining=left,visits=count,components=components,
              visits_upper_only=not audit and field!='n',source_est=rate_source,block_est=rate_visits,
              charge=cpu,deficit=[max(0,k-free) for k in cpu],
              wall_shared40=[k*128/40 for k in cpu],disk=space,auxiliary=aux,compact=disk,
              storage_gap=max(0,space[1]-out['storage_free']),file_extrapolation=int(count*n['items']/n['visits']))
    if s.get('totals'):
        out['unique_cells']=audit['owner_cells']
        out['response']=sum(r['response'] for r in rows)
        out['uncompressed_48x4']=s['n']*768
    return out

if __name__=='__main__':
    q=project()
    for k,a in q['scenarios'].items():print(k,a['remaining'],*[np.round(a[key],3) for key in ('charge','disk','wall_shared40','deficit')])
    print(q['totals'],q['paid'],q['production_free'],q['aux_per_visit'])
    path=Path(sys.argv[1]) if len(sys.argv)>1 else base/'v227_cost.json'
    path.write_text(json.dumps(q,indent=2,allow_nan=False)+'\n')
