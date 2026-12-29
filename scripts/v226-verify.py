"""Verify the shareable evidence; optionally regenerate all five figures in isolation."""
from pathlib import Path
import hashlib,json,subprocess,sys,os,tempfile
root=Path(__file__).resolve().parents[1]
os.chdir(root)
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
manifest=Path('results/summary/v226_manifest.json')
if '--seal' in sys.argv:
    keys=['docs/*v226.md','reports/*v226*.md','reports/experiment_A_v2.26*.md',
          'src/deep_pm/*_v226.py','scripts/v226*','tests/test_v226_public.py',
          'figures/v226/*.png','figures/v226/*.pdf','results/summary/v226_*',
          'figures/v226/*.csv','src/deep_pm/paper_figures_v25.py']
    files=sorted(set(p for k in keys for p in Path('.').glob(k) if p!=manifest))
    manifest.write_text(json.dumps({str(p):sha(p) for p in files},indent=2)+'\n')
expected=json.loads(manifest.read_bytes())
for name,d in expected.items():
    if sha(Path(name))!=d:raise ValueError(name)
print('Verified',len(expected),'files')
env=dict(os.environ)
env['PYTHONPATH']=str(root/'src')+os.pathsep+env.get('PYTHONPATH','')
subprocess.run([sys.executable,'-m','pytest','-q','tests/test_v226_public.py'],env=env,check=True)
def read(k):return json.loads(Path('results/summary/v226_'+k+'.json').read_text())
assert read('lock')['n']==read('coverage')['n']==sum(i['sizes']['ground'] for i in read('lock')['parts'].values())
a=read('audit')
checks=read('checks')
assert checks['dual']==read('coverage')['dual']
assert sum(checks['full'].values())==sum(row[0] for row in checks['n_tables'])==a['rows']
assert all(row[1]>0 and row[2]<1e-8 for row in checks['n_tables'])
assert read('ledger')['open']==0
assert a['check']=='passed' and a['rows']==read('lock')['n']+read('replay')['reconstructed']['sizes']['ground']
assert read('decision')['W']==read('error')['W']=='W0' and read('decision')['E']=='repeat'
assert read('test')['shift_pass']==read('decision')['applied']==False
assert read('test')['authorization']['control']==sha(Path('results/summary/v226_zero.json'))
assert read('ledger')['regular_remaining']>=2 and read('ledger')['cpu']['charged']<=1.20
for k,h in read('decision')['inputs'].items():assert sha(Path('results/summary/v226_'+k+'.json'))==h,k
for k in ('21','22'):
    m=read('test')['summary']['test/'+k+'/point']
    u=read('test')['interval'][k]
    assert m['n']==u['n'] and m['T']['nmad']==m['minus']['nmad']
    assert sum(row[-2] for row in read('spatial')['summary']['test/'+k]['values'])==u['spatial']['n']
if '--redraw' in sys.argv:
    with tempfile.TemporaryDirectory() as t:
        env=dict(os.environ)
        env['PYTHONPATH']=str(root/'src')+os.pathsep+env.get('PYTHONPATH','')
        subprocess.run([sys.executable,'scripts/v226-figures.py',t],check=True,env=env)
        figs=[Path(f) for f in expected if f.startswith('figures/') and f.endswith(('.png','.pdf'))]
        assert len(figs)==10
        for path in figs:
            if sha(Path(t)/path.name)!=expected[str(path)]:raise ValueError(path)
        print('Reproduced all 10 PDF and PNG files exactly')
