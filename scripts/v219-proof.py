"""Verify frozen inputs, generated readouts and de-identified delivery without catalogue access."""
import hashlib
import json
from pathlib import Path
import re
import subprocess
from math import isclose

data=Path('results/summary')
plots=Path('figures/v219')
code=Path('src/deep_pm')
def table(k):
    return json.loads((data/f'v219_{k}.json').read_text())
def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def old(version,path):
    return hashlib.sha256(subprocess.check_output(['git','show',f'{version}:{path}'])).hexdigest()

release='83bcffaa47fc3a3d709cdef079d667d6f3b52e6932fe8413bec2f8b23810758b'
protocol=sha('docs/protocol_v219.md')
assert protocol==old('4611dc0','docs/protocol_v219.md')
assert old('bb3d50e','paper/manuscript.md')==sha('paper/manuscript.md')
for k in ('footprint','intake','isolation','power'):
    p=data/f'v219_{k}.json'
    assert sha(p)==old('bb6b4dd',p)
p0=table('p0_audit')
for k,digest in p0['source_signatures'].items():
    assert digest==sha(data/f'{k}.json'),k
assert p0['probes']['probe_sha']==sha(data/'v219_p0.json')
assert sha(plots/'00_J_pairs.pdf')==p0['figure']['pdf_sha']
assert not table('p0')['errors'] and p0['release']==table('p0')['release']==release
assert (p0['parent'],p0['finite']['n'],p0['main_joint']['n'])==(902921192,518647598,270734256)
assert sum(p0['main_modes'][s] for s in ('joint_multi_epoch','joint_two_epoch'))==270734256
assert p0['main_modes']['joint_multi_epoch']==262680024
label=table('isolation')
assert label['sign']['source']==table('intake')['sha']
assert protocol==label['sign']['protocol']==table('footprint')['code'][-1]
assert table('power')['input']==table('replay_seal')['sign']['list']==label['list']
assert table('field')['base']==label['sign']['base']==release
assert table('field')['code']==sha(code/'stellar_field_v217.py')
assert table('field')['protocol']==sha('docs/protocol_v218.md')
assert table('replay_seal')['sign']['field']==sha(data/'v219_field.json')
assert table('history')['code']==sha(code/'stellar_history_v219.py')
assert table('terminal')['input']==table('replay_seal')['sha']==table('decision')['terminal_input']
assert table('terminal')['code']==sha(code/'stellar_final_v219.py')==old('bb6b4dd',code/'stellar_final_v219.py')
assert table('gaia')['base']==release
assert table('gaia')['export']['script_sha']==sha('scripts/v219-gaia-export.py')
assert table('gaia')['code']==sha(code/'stellar_gaia_v219.py')
assert table('decision')['decision']=='retain_J'
err=old('bb6b4dd',code/'stellar_errors_v219.py')
stages=['dev','new','fresh','extra','seal']
for k in stages:
    replay=table('replay_'+k)
    assert replay['collision']==0 and replay['max_relative_J']<1.e-8
    assert replay['sign']['code']==sha(code/'stellar_replay_v219.py')
    assert replay['sign']['protocol']==protocol
    assert table('groups_'+k)['input']==replay['sha']
    assert table('groups_'+k)['worker']==sha(code/'stellar_groups_v219.py')
    if k!='seal':
        assert replay['max_J_difference']==0
        assert table('errors_'+k)['signature']==sha(data/f'v219_replay_{k}.json')
        assert table('errors_'+k)['worker']==err
assert sum(table('replay_'+k)['n'] for k in stages[:-1])==357983
assert sum(table('replay_'+k)['nvis'] for k in stages[:-1])==14381854
assert label['n']==table('replay_seal')['n']==40994
assert sum(v['0-100']['novel'].get('both',0) for v in table('history')['extended'].values())==0
for k,digest in table('group_figure_sources').items():
    p=next(base/k for base in (data,plots,Path('scripts')) if (base/k).exists())
    assert sha(p)==digest, k
for ext in ['pdf','png']:
    assert len(list(plots.glob('*.'+ext)))==7
ledger=table('ledger')
assert ledger['open']==0 and not ledger['gpu']['charged']
cost=sum(a['units']*a['seconds']/921600 for a in ledger['allocations'])
assert isclose(cost,ledger['cpu']['charged']) and cost<.45
assert sum(a['state']=='FAILED' for a in ledger['allocations'])==1
out=data/'v219_proof.json'
sources=[p for pattern in ('scripts/v219-*','src/deep_pm/*v219.py','tests/*v219*.py',
         'docs/*v219*.md','reports/*v219*.md','reports/experiment_A_v2.19*.md',
         'results/summary/v219_*.json','figures/v219/*')
         for p in sorted(Path('.').glob(pattern)) if p.is_file() and p!=out]
for p in sources:
    if p.suffix=='.json':
        json.loads(p.read_text(),parse_constant=lambda x: (_ for _ in ()).throw(ValueError(x)))
    if p.suffix=='.md':
        for u in re.findall(r'\]\(([^)]+)\)',p.read_text()):
            if '://' not in u:
                assert (p.parent/u.split('#')[0]).exists() or (p.parent/u.split('#')[0]).resolve()==out.resolve(),(p,u)
report=dict(anchor='bb3d50e',protocol_commit='4611dc0',pre_open='bb6b4dd',release_before=release,
            release_after=release,protocol=protocol,selection=label['list'],field=sha(data/'v219_field.json'),
            terminal_input=table('terminal')['input'],pre_fix_errors=err,paired_readouts=1,
            guard=dict(target=.45,cpu_cap=.8,first_cap=.05,reserve=.15,gpu_adopted_cap=0),
            charged_cpu=cost,physical_core_hours=ledger['cpu']['physical'],charged_gpu=0,
            peak_step_gib=max(a['peak_gib'] for a in ledger['allocations']),
            signed_files={str(p):sha(p) for p in sources})
out.write_text(json.dumps(report,indent=2)+'\n')
print('verified',len(sources),'files, CPU',cost, 'release',release)
