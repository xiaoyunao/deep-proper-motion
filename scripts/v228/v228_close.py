"""Last private verification. On compute nodes obtain PScratch usage from Lustre."""
from pathlib import Path
import re, os, sys, json, hashlib, subprocess, time
import v228_clean as g
d,v=g.d,g.v
assert __debug__ and v.name=='v2.28'
def actual():
    a=g.call('lfs','quota','-u',os.environ['USER'],os.environ['PSCRATCH'])
    item=re.search(r'(?m)^\s*(?:/\S+\s+)?(\d+)\*?\s+(\d+)\s+\d+\s+-\s+(\d+)\*?\s+(\d+)\s+\d+\s+-\s*$',a)
    assert item, 'no live billing quota for PScratch'
    used,quota,entries,limits=map(int,item.groups())
    assert quota==20*2**30 and limits==10000000
    return [used*1024,entries]
def read(name):
    return json.loads((v/name).read_bytes())
def test():
    assert read('cold.json')['cold']
    assert read('cold.json')['entry']==g.sha(v.parent/'v2.27/release.json')
    for key in ['paired_main','paired_audit','north','motion','raw','raw_identity',
                'gaia/gaia','census/checks','census/reverse','area/area','equal','v228_groups','replay2/replay']:
        assert read(key+'.json')
    assert not (d/'before.json').exists()
    g.quickseal()
    print('Lustre',actual())
def apply():
    test()
    assert len(sys.argv)==3 and sys.argv[2]==g.sha(d/'restore.json')
    g.space=actual  # only change from pilot: GPFS cli absent on CPU nodes
    g.apply(sys.argv[2])
def verify():
    a,z,r,p,o=map(g.load,['owner','dependencies','restore','before','after'])
    assert p['seals']==[g.sha(d/(s+'.json')) for s in ['owner','dependencies','restore']]
    assert g.sha(d/'removed.jsonl')==o['log']
    removed=[json.loads(x) for x in (d/'removed.jsonl').read_text().splitlines()]
    assert len(removed)==len(r['items'])==o['n']
    assert {row[0]:row[1:] for row in removed}==r['items']
    assert all(not os.path.lexists(v.parent/k) for k in r['items'])
    assert z['seal']==g.quickseal() and g.exclusive(Path(r['tar']))==r['origin']
    assert g.exclusive(v/'pilot2/private_mask.npy')==r['pilot']
    pcounts={}
    for row in removed:
        tag='pilot' if row[0].startswith('v2.28/') else ('compiler' if '/cc' in row[0] and row[0].endswith('.s') else 'unpacked')
        t=pcounts.setdefault(tag,[0,0,0])
        t[0]+=1;t[1]+=row[-3];t[2]+=row[-2]
    assert read('cold.json')==read('cold_after.json')
    out=dict(before=p['quota'],after=o['quota'],delayed=actual(),logical=o['logical'],allocated=o['allocated'],
             seals=p['seals'],removed=o['log'],groups=pcounts,files=o['n'],unverified=len(r['unverified']),
             cold=g.sha(v/'cold_after.json'),archive=g.sha(v/'cold.json'))
    with (v/'cleanup_summary.json').open('x') as f:json.dump(out,f)
    print(out)
if __name__=='__main__':{'test':test,'apply':apply,'verify':verify}[sys.argv[1]]()
