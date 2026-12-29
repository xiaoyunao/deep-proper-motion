"""Verify the shareable evidence; optionally regenerate all six figures in isolation."""
from pathlib import Path
import hashlib,json,subprocess,sys,os,tempfile
root=Path(__file__).resolve().parents[1]
os.chdir(root)
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
manifest=Path('results/summary/v225_manifest.json')
if '--seal' in sys.argv:
    keys=['docs/*v225.md','reports/*v225*.md','reports/experiment_A_v2.25*.md',
          'src/deep_pm/*_v225.py','scripts/v225*','tests/test_v225_public.py',
          'figures/v225/*.png','figures/v225/*.pdf','results/summary/v225_*',
          'results/summary/v224_cluster_controls.json','src/deep_pm/paper_figures_v25.py']
    files=sorted(set(p for k in keys for p in Path('.').glob(k) if p!=manifest))
    manifest.write_text(json.dumps({str(p):sha(p) for p in files},indent=2)+'\n')
expected=json.loads(manifest.read_bytes())
for name,d in expected.items():
    if sha(Path(name))!=d:raise ValueError(name)
print('Verified',len(expected),'files')
subprocess.run([sys.executable,'tests/test_v225_public.py'],check=True)
if '--redraw' in sys.argv:
    with tempfile.TemporaryDirectory() as t:
        env=dict(os.environ)
        env['PYTHONPATH']=str(root/'src')+os.pathsep+env.get('PYTHONPATH','')
        subprocess.run([sys.executable,'scripts/v225-figures.py',t],check=True,env=env)
        figs=[Path(f) for f in expected if f.startswith('figures/')]
        assert len(figs)==12
        for path in figs:
            if sha(Path(t)/path.name)!=expected[str(path)]:raise ValueError(path)
        print('Reproduced all 12 PDF and PNG files exactly')
