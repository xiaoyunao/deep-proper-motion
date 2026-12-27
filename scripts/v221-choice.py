"""Use development only. Reject missing evidence before comparing gain."""
import json,hashlib
from pathlib import Path
root=Path('results/summary')
def file(s):return root/f'v221_{s}.json'
def select(d):
    assert not d['gate']['start']
    rows={}
    for label in ('T10','T01','T','all'):
        i=d['order'].index(label)
        limits=[.30,.30,3,.5,3,3]
        tests=[d['pm'][q] for q in ['QSO21','QSO22']]
        upper=[v['risk'][1][i] for v in tests]
        gain=[v['gain'][0][i] for v in tests]
        rows[label]=dict(upper=upper,gain_lower=gain,protected=all(a is not None and a<=b for t in upper for a,b in zip(t,limits)))
    assert not any(v['protected'] for v in rows.values())
    return dict(rows=rows,gate=d['gate'],candidate='T',eligible=False,primary='outside/QSO22',default='J')
if __name__=='__main__':
    out=select(json.loads(file('stats_dev').read_text()))
    out['inputs']={s:hashlib.sha256(file(s).read_bytes()).hexdigest() for s in ('stats_dev','lock','pilot','dev','narrow','inject_dev')}
    file('choice').write_text(json.dumps(out,indent=2)+'\n')
