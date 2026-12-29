"""Public replay: verify signatures, cohort arithmetic, covariance tests and deterministic redraw."""
from pathlib import Path
import json, sys, hashlib, subprocess, os, tempfile, runpy, math
root=Path(__file__).resolve().parents[1]
os.chdir(root)
sys.path.insert(0,str(root/'src'))
if not __debug__:
    raise RuntimeError('verification requires assertions')
def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def read(name):
    return json.loads(Path('results/summary',name+'.json').read_bytes())
def run(*args):
    env=dict(os.environ)
    env['PYTHONPATH']=str(root/'src')+os.pathsep+env.get('PYTHONPATH','')
    subprocess.run([sys.executable,*args],check=True,env=env)
manifest=Path('results/summary/v227_manifest.json')
if '--seal' in sys.argv:
    pats=['docs/*v227.md','reports/*v227*.md','reports/experiment_A_v2.27*.md',
          'src/deep_pm/*_v227.py','scripts/v227*','tests/*v227.py','figures/v227/*.png',
          'figures/v227/*.pdf','results/summary/v227_*','src/deep_pm/paper_figures_v25.py',
          'src/deep_pm/metrics_v226.py','results/summary/v226_test.json','results/summary/v226_spatial.json',
          'results/summary/v223_area.*','results/summary/v226_ledger.json']
    files=sorted(set(f for pat in pats for f in Path('.').glob(pat) if f!=manifest and f.is_file()))
    manifest.write_text(json.dumps({str(f):sha(f) for f in files},indent=2)+'\n')
expected=json.loads(manifest.read_bytes())
for name,sign in expected.items():
    assert sha(name)==sign,name
plan,p,s,a,g,h,b,c,ar=[read('v227_'+x) for x in 'plan production score audit groups history ledger cost area'.split()]
assert plan['task']=='d2ab714eb0bd87a044da954bbdcc87a884adfe1ccb9a89a08a146cd91e24344a'
assert plan['protocol']==sha('docs/protocol_v227.md')
assert read('v227_split_cov')['passed']
nt=read('v227_nights')
assert nt['release']==p['signature']
assert nt['changed']==s['vs_parent']['nights']==nt['unfilled_matches_nsc_nights']==nt['reconstructed_matches_nights']==nt['stored_matches_nights']
assert nt['unresolved']==nt['label_disagreements']==0
for k,n in zip('ABC',[262680024,73920227,23542832]):
    assert n==sum(nt[k+'_'+name] for name in ('processed','partial','no_local'))
assert a['queries']['index_buckets']==256 and p['index_bytes']==8*p['n']
assert p['unmatched']==0
assert p['signature']==s['release']==g['release']==a['signature']==c['signature']==ar['signature']
assert s['solved']==s['n']==a['n']==p['n']==ar['totals']['n']==sum(j[0] for j in a['details'].values())
assert c['totals']['visits']==sum(j[1] for j in a['details'].values())
assert list(h['panels'][k]['cells'] for k in ('test','control'))==[599,642]
assert a['negative'] and a['raw']>0 and a['revised']>0 and a['probe']>0
for part in p['batches']:
    assert part['anchors']==plan['anchors']
    assert part['knots']['total']==part['knots']['hot']+part['knots']['cold']
    for j,rec in part['parts'].items():
        assert a['details'][j][:2]==[rec['n'],rec['visits']]
        assert sum(rec['states'].values())==rec['n']
assert ar['complete']==a['owner_cells']==sum(z['n']>0 for z in ar['cells'])
assert len(ar['cells'])==len(set(z['cell'] for z in ar['cells']))==43200
assert math.isclose(ar['whole'],ar['totals']['area']+ar['totals']['hole'],abs_tol=1.e-6)
for t,n,k in zip('ABC',[262680024,73920227,23542832],['n','b','c']):
    assert n-c['scenarios'][t]['remaining']==ar['totals'][k]
    assert c['totals'][k]==ar['totals'][k]
assert s['flow']['point']==sum(s['summary']['fresh/'+k]['n'] for k in ('bright','21','22','faint','unknown'))
for k in ('21','22'):
    u=s['summary']['fresh/'+k]
    v=[s['summary']['fresh/'+k+'/'+z] for z in ['single','multi']]
    assert u['n']==sum(a['n'] for a in v)
    if all('T' in a for a in v):
        assert u['T']['count20']==sum(a['T']['count20'] for a in v)
    assert s['maps'][k]['n']+s['holes'][k]['under10']==u['n']
assert g['production']['cross']['partitions']>1
assert b['open']==0 and b['regular_remaining']>=2 and b['peak_kib']<1.6*1024**3 and b['peak_items']<=100000
assert math.isclose(read('v226_ledger')['regular_remaining']-b['regular_spent'],b['regular_remaining'])
assert b['regular_spent']<=1.2 and b['additional_spent']<=50
assert math.isclose(b['regular_spent']+b['additional_spent'],b['cpu']['charged'])
assert b['cpu']['charged']<=b['cap']<=51.2 and b['gpu']['charged']==0
assert math.isclose(sum(j['units']*j['seconds'] for j in b['allocations'])/921600,b['cpu']['charged'])
assert sum(j['charged'] for j in b['allocations'] if j['phase']=='pilot')<=min(.03,.1*b['cap'])
print('Verified',len(expected),'files and',p['n'],'signed source counts')
run('-m','pytest','-q','tests/test_split_v227.py','tests/test_catalogue_v227.py')
with tempfile.TemporaryDirectory() as tmp:
    run('scripts/v227-cost.py',str(Path(tmp)/'v227_cost.json'))
    run('scripts/v227-tables.py',tmp)
    if '--redraw' in sys.argv:
        run('scripts/v227-wide-figures.py',tmp)
    with tempfile.TemporaryDirectory() as tables:
        doc=Path(tables)/'v227_science_tables.md'
        run('scripts/v227-science-tables.py',str(doc))
        assert sha(doc)==expected['reports/v227_science_tables.md']
    names=list(Path(tmp).iterdir())
    assert len(names)==(16 if '--redraw' in sys.argv else 6)
    for f in names:
        k=('figures/v227/' if f.suffix in ('.pdf','.png') else 'results/summary/')+f.name
        assert sha(f)==expected[k],k
    print('Reproduced',len(names),'tables/figures byte-for-byte')
