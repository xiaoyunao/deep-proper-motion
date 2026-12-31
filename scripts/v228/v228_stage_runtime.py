"""Restore an existing wheel to private CFS, without changing the live runtime."""
import sys,os,shutil,subprocess,stat,json,hashlib
from pathlib import Path
from v228_protect import v,out,root
from deep_pm.catalogue_v226 import sha
kit=out.parent/'recovery-8e67c0a'
assert kit.resolve()==kit and not kit.stat().st_mode&0o077
runtime=v.parent/'v2.2/runtime'
files={}
def add(p,rel):
 assert p.is_file() and p.resolve()==p and p.stat().st_uid==os.getuid()
 target=kit/rel
 target.parent.mkdir(mode=0o700,exist_ok=True,parents=True)
 assert target.resolve()==target and kit in target.parents
 if not target.exists():
  with target.open('xb') as dst,p.open('rb') as src:shutil.copyfileobj(src,dst,1<<20)
 assert sha(target)==sha(p)
 files[str(rel)]=sha(target)
for package in ('pyarrow','pyarrow-17.0.0.dist-info'):
 for p in sorted((runtime/package).rglob('*')):
  if p.is_dir() or '__pycache__' in p.parts:continue
  add(p,Path('runtime')/p.relative_to(runtime))
add(Path(__file__).with_name('v228_runtime.py').resolve(),'tests/runtime.py')
add(Path(__file__).with_name('v228_cold.py').resolve(),'tests/cold.py')
assert len(files)>10
manifest=kit/'pyarrow.json'
if not manifest.exists():
 with manifest.open('x') as fp:json.dump(files,fp,sort_keys=True)
assert files==json.loads(manifest.read_bytes())
print('runtime',len(files),sha(manifest),flush=True)
tmp=v/('cold_runtime.'+os.environ['SLURM_JOB_ID']+'.tmp')
with tmp.open('x') as fp:
 subprocess.run([sys.executable,'-IBu','tests/runtime.py',str(kit.parent)],cwd=kit,check=True,stdout=fp,env={k:v for k,v in os.environ.items() if k not in ('PYTHONPATH','PSCRATCH','v','b','k','TMPDIR','XDG_CACHE_HOME')})
assert json.loads(tmp.read_bytes())['cold']
with (v/'cold.json').open('xb') as fp:fp.write(tmp.read_bytes())
print(tmp.read_text())
