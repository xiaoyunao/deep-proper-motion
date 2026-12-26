"""Public chain of custody only. Real measurements never leave the private system."""
import hashlib
import json
from pathlib import Path

D=Path('results/summary')
F=Path('figures/v217')
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def file(k):return D/f'v217_{k}.json'
def data(k):return json.loads(file(k).read_text())
def code(k):return digest(Path('src/deep_pm')/f'stellar_{k}_v217.py')

inputs=data('field')
proof=data('proof')
assert proof['code']==code('final') and proof['active_matches']==0 and proof['release']==inputs['base']
assert inputs['protocol']==digest(Path('docs/protocol_v217.md'))
assert inputs['code']==code('field')
assert inputs['base']==data('fresh_footprint')['anchor']==data('intake')['base']==data('edges')['production']
assert data('intake')['sha']==data('fresh_net')['source']
assert data('intake')['selection']==data('fresh_footprint')['selection']
assert data('fresh_footprint')['code']==code('fresh')
assert data('edges')['code']==code('edges')
assert data('edges')['baseline']==digest(D/'v216_edges.json')
assert data('cluster')['joint']==sum(sum(x) for x in data('cluster')['flow']['joint'].values())
for i,stage in enumerate(['dev','new','fresh']):
    t=data(stage+'_fit')
    sig=t['inputs']
    assert sig['source']==inputs['sources'][i]
    assert sig['field']==digest(file('field'))
    assert sig['code'][-1]==code('fit')
    if stage!='fresh':
        assert sig['control']==json.loads((D/f'v216_{stage}_fit.json').read_text())['sha']
    else:assert sig['net']==data('fresh_net')['sha']
    details=data('diagnostics_'+stage)
    assert details['code']==code('check')
    receipt=data('summary_'+stage)
    assert receipt['source']==t['sha']==details['sha']
    assert receipt['code'][0]==code('scores')
    for name,sha in receipt['products'].items():
        assert digest(D/('v217_'+name))==sha,name
    scores=data('metrics_'+stage)
    sky=data('spatial_'+stage)
    assert scores['modes']==''.join(sky['methods'])=='JLT'
    for sample,n in details['source'].items():
        if sample=='cluster':continue
        assert n==scores['metrics'][sample+'_0']['multi']['n']
    for label,block in sky['replay'].items():
        assert block['n']==scores['metrics'][label+'_0']['multi' if label=='held' else 'joint']['n']
    strict=proof['analysis'][stage]
    assert strict['source']==t['sha']
    assert strict['held']['n']+details['pilot']['held']==details['source']['held']
    for kind,r in sky['pairs'].items():
        if 'errors' not in r:continue
        values=[q['midpoint']['estimate'] for q in r['errors'].values()]
        assert len(set(values))==1
    print(stage,t['tracks'],t['visits'])
for f in D.glob('v217_*.json'):
    q=f.read_text()
    assert not any(s in q for s in ('/pscratch/','/global/','/Users/','/home/','_id":','access_token','private_key'))
    json.loads(q,parse_constant=lambda s:1/0)
edge=json.loads((F/'01_edges.json').read_text())
assert edge['input']==digest(file('edges')) and edge['code']==code('edges')
plots=json.loads((F/'plots_fresh.json').read_text())
assert plots['code']==code('plots')
assert all(digest(file(x+'_fresh'))==h for x,h in plots['inputs'].items())
for stem in ['01_edges','02_angular_fresh','03_qso_fresh']:
    assert (F/(stem+'.pdf')).read_bytes().startswith(b'%PDF')
    assert (F/(stem+'.png')).read_bytes().startswith(b'\x89PNG')
ledger=data('ledger')
assert ledger['cpu']['charged']<=.60 and not ledger['gpu']['charged'] and not ledger['open']
print('Verified tables, protocol, paired controls, figures and charges.')
