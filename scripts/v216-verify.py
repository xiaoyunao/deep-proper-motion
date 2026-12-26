"""Only run on aggregate tables and rendered plots. No data credentials required."""
import json
from pathlib import Path
from hashlib import sha256
import sys
D=Path('results/summary')
def digest(p):return sha256(p.read_bytes()).hexdigest()
def data(s):return json.loads((D/('v216_'+s+'.json')).read_text())

for stage in sys.argv[1:] or ['dev','new']:
    receipt=data('summary_'+stage)
    assert receipt['source']==data(stage+'_fit')['sha']
    assert data('flow_'+stage)['signature'][3]==digest(Path('docs/protocol_v216.md'))
    assert data('flow_'+stage)['signature'][1]==data(stage+'_net')['sha']
    for name,sha in receipt['products'].items():
        assert digest(D/('v216_'+name))==sha,name
    for sub in [stage,stage+'3']:
        z=data('metrics_'+sub)
        a=data('spatial_'+sub)
        assert z['modes']==''.join(a['methods'])
        for sample,block in a['replay'].items():
            assert block['n']==z['metrics'][sample+'_0']['multi' if sample=='held' else 'joint']['n']
    print('Verified',stage,data(stage+'_fit')['tracks'])
for f in D.glob('v216_*.json'):
    q=f.read_text()
    assert not any(s in q for s in ('/pscratch/','/global/','/Users/','/home/','_id":','access_token','private_key'))
    json.loads(q,parse_constant=lambda s:1/0)
if not sys.argv[1:]:
    transfer=data('transfer')
    assert transfer['code']==digest(Path('src/deep_pm/stellar_final_v216.py'))
    for stage in ('new','dev'):
        assert transfer[stage]==data(stage+'_fit')['sha']
        assert data('summary_'+stage)['code']==digest(Path('src/deep_pm/stellar_readout_v216.py'))
        assert data('flow_'+stage)['signature'][4:6]==[digest(Path('src/deep_pm/stellar_'+m+'_v216.py')) for m in ('early','variance')]
    for key in ('run','night'):
        assert len(transfer[key])==10
        assert sum(z['test'] for z in transfer[key])==data('metrics_new')['metrics']['test_0']['multi']['n']
        assert all(z['repeat']['n']>=200 for z in transfer[key])
    assert data('cluster')['joint']==sum(sum(x) for x in data('cluster')['flow']['joint'].values())
    assert data('proof')['sha']==data('intake')['base']
    assert data('ledger')['cpu']['charged']<=2 and data('ledger')['gpu']['charged']==0
    figs=list(Path('figures/v216').glob('*.pdf'))
    assert len(figs)>=8
    for path in figs:
        assert path.read_bytes().startswith(b'%PDF')
        assert path.with_suffix('.png').read_bytes().startswith(b'\x89PNG')
    print(len(figs),'figure pairs')
