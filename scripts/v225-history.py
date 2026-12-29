"""Public historical checks independent of private trial outcomes."""
from pathlib import Path
import hashlib,json
import numpy as np
D=Path('results/summary')
data={}
def read(n):
    raw=(D/(n+'.json')).read_bytes()
    data[n]=hashlib.sha256(raw).hexdigest()
    return json.loads(raw)
x=read('v224_selection')['results']['confirmation']['bins']
h=read('v224_evaluate')['samples']
trend={k:[[v['lo'],v['n'],*v['med']] for v in a['r'] if v['lo']>=21] for k,a in x['trend'].items()}
hist={}
for label,expected in [('all',[.373,.542,.023,.343,.662]),('hq',[-.139,-.506,-1.235,-.461,-.185])]:
    s=h[label+'22']
    r=[s['folds'][str(i)]['J']['slopes'][0] for i in range(5)]
    np.testing.assert_allclose(np.array(r)[:,1],expected,atol=.00051)
    hist[label]=[s['n'],s['J']['n_slope'],s['J']['slopes'],r]
g=read('v220_results_eval')
p=g['pm']['QSO/22']
j={k:p['estimate'][g['order'].index(k)][:2] for k in ['C0','gal','k','L','J']}
assert p['n']==927 and p['visits']==17776
np.testing.assert_allclose(np.array(list(j.values()))[:,1],[-.336,.421,.780,.780,.544],atol=.00055)
q=read('v212_pairs')['confirmation']['frozen']['by_mag']['22']['trends']
out=dict(sigs=data,half=trend,slopes=hist,reference=q,replay=j)
(D/'v225_history.json').write_text(json.dumps(out,indent=2)+'\n')
print(hist,trend)
