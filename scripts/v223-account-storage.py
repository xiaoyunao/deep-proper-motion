"""Audit completed batches in place. Never removes, restores, or schedules anything."""
from pathlib import Path
import hashlib
import json
import os
import sys

from deep_pm.accept_guard_v223 import seal,GUARD


def file_sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def audit(path,checks):
    rows=[json.loads(x) for x in path.read_text().splitlines()]
    a,last=rows[0],rows[-1]
    assert [r['state'] for r in rows]==['begin']+['intent','removed']*a['count']+['complete']
    assert all(last[k]==a[k] for k in ['batch','seals','count','logical','allocated'])
    assert a['seals']==[x['seal'] for x in checks] and len(set(a['seals']))==3
    assert len({x['evidence'] for x in checks})==3
    for s,r in zip('ABC',checks):
        assert r['stage']==s and r['status']=='PASS' and r['guard']==GUARD and r['batch']==a['batch']
        assert r['seal']==seal({k:v for k,v in r.items() if k!='seal'})
        assert r['evidence']==seal(r['proof']) and r['timestamp']<=a['time']
    assert len({r['object_sha'] for r in rows[1:-1:2]})==a['count']
    assert all([r['index'] for r in rows[i:-1:2]]==list(range(a['count'])) for i in (1,2))
    assert all(sum(r[k] for r in rows[2:-1:2])==a[k] for k in ['logical','allocated'])
    return dict(files=a['count'],logical=a['logical'],allocated=a['allocated'],
                stages=a['seals'],batch=a['batch'],journal=file_sha(path))


def remote(root):
    import deep_pm.accept_storage_v223 as gate
    d=root/'private_storage'
    ref=file_sha(root/'receipts/cold.json')
    batches=[]
    for f in sorted(d.glob('*.jsonl')):
        prefix,_,group=f.stem.rpartition('-')
        if f.stem in ('spill','pending'):prefix,group=f.stem,''
        load=lambda p:gate.record(p)['body'] if prefix else gate.record(p)
        sep=prefix+'-' if prefix else ''
        suffix='-'+group if group else ''
        post=load(d/(sep+'post'+suffix+'.json'))
        c=[load(x) for x in d.glob(sep+'C'+suffix+'-*.json')]
        c=[e for e in c if e['checks'][2]['seal']==post['actual']['seals'][2]]
        assert len(c)==1
        row=audit(f,c[0]['checks'])
        assert row['journal']==post['journal'] and post['after']['result']==ref
        batches.append(dict(role=f.stem,**row))
    inventories={}
    for name in ['scratch','home']:
        f=root/('private_inventory_'+name)/'inventory.json'
        info=gate.read(f)
        inventories[name]=dict(sha=file_sha(f),total=info['total'],seconds=info['seconds'],errors=len(info['errors']))
    return dict(cold=ref,batches=batches,root_counts=inventories)


def mac(root):
    d=root/('mac-public-'+GUARD[:10])
    def check(p):
        x=json.loads(p.read_text())
        assert x['sha']==seal(x['body'])
        return x['body']
    out=[]
    for phase in ('pilot','remaining'):
        run=check(d/('completed-'+phase+'.json'))
        closed=check(d/('verified-'+phase+'.json'))
        assert closed['local']==seal(run)
        entry=check(d/('C-'+phase+'.json'))
        parts=[audit(d/f'removal-{i}.jsonl',c) for i,c in entry['checks'].items()]
        assert {x['journal'] for x in parts}=={x['journal'] for x in run['actual']}
        for k in ['files','allocated','logical']:
            assert run['totals'][k]==sum(q[k] for q in parts)
        out.append(dict(role=phase,**run['totals'],journals=parts))
    return dict(batches=out)


if __name__=='__main__':
    assert __debug__
    if sys.argv[1:]==['mac']:
        d=Path.home()/'.local/share/deep-proper-motion/v223'
        result=mac(d)
        f=d/'public_mac.json'
        if not f.exists():
            with f.open('x') as o:json.dump(result,o,indent=2)
        assert result==json.loads(f.read_text())
    elif sys.argv[1:]==['remote']:
        d=Path(os.environ['PSCRATCH'])/'deep-proper-motion/v2.23'
        result=remote(d)
        f=d/'public_storage.json'
        if not f.exists():
            with f.open('x') as o:json.dump(result,o,indent=2)
        assert result==json.loads(f.read_text())
    else:raise SystemExit('mac | remote')
    print({k:sum(r[k] for r in result['batches']) for k in ('files','logical','allocated')})
