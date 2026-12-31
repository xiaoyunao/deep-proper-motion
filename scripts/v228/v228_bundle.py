"""Preserve the full reader, sealed plan and original receipts. Requires a cold read in another interpreter."""
from pathlib import Path
import hashlib,os,json,sys,shutil,subprocess,stat
from v228_protect import root,out,area,doc,stamp
from deep_pm.catalogue_v226 import sha
import importlib.metadata
from deep_pm import catalogue_v227,catalogue_v226,lookup_v227,widescore_v227
v=root.parent/'v2.28'
src=Path.cwd()
bundle=out.parent/'recovery-8e67c0a'
bundle.mkdir(mode=0o700,exist_ok=True)
assert bundle.resolve()==bundle and not bundle.stat().st_mode&0o077
lines={}
def add(f,d):
 f=Path(f)
 assert f.is_file() and f.resolve()==f and '..' not in d
 p=bundle/d; p.parent.mkdir(mode=0o700,parents=True,exist_ok=True)
 assert p.resolve()==p
 s=stamp(f.stat())
 sig=sha(f)
 if not p.exists():
  with p.open('xb') as op,f.open('rb') as ip:shutil.copyfileobj(ip,op,1<<20)
 assert sha(p)==sig and s==stamp(f.stat())
 lines[d]=[p.stat().st_size,sig]
for name in ('catalogue_v226.py','catalogue_v227.py','lookup_v227.py'):
 assert sha(src/'reader'/name)==sha(Path(sys.modules['deep_pm.'+name[:-3]].__file__))
 add(src/'reader'/name,'reader/deep_pm/'+name)
p=bundle/'reader/deep_pm/__init__.py'
if not p.exists():p.write_bytes(b'')
lines['reader/deep_pm/__init__.py']=[0,sha(p)]
for name in ['catalogue_v227.md','progress_v227.md','protocol_v227.md','extension_v227.md']:
 add(src/'reader'/name,'reader/'+name)
for f in (src/'kit').iterdir():add(f,'kit/'+f.name)
for name in ['source.json','files.nul']:add(v/name,'restore/'+name)
for name in ['v228_archive.py','v228_protect.py','v228_bundle.py','pins']:add(src/name,'restore/'+name)
for n,sig in doc['batches'].items():
 p=root/'products'/n/'complete.json'
 assert sha(p)==sig
 add(p,str(p.relative_to(root)))
for item in doc['parts'].values():
 p=root/item['path']
 for name in ('part.json','read.json','test.json'):
  f=p.with_name(name)
  if f.exists():add(f,str(f.relative_to(root)))
for sub in ['run','meta','public']:
 for f in (root/sub).rglob('*'):
  if f.is_file() and not f.is_symlink() and '__pycache__' not in f.parts:
   add(f,str(f.relative_to(root)))
for f in list(root.glob('*.source'))+[root/'task.md',root/'ledger.json',root/'wide/roster.json',root/'wide/roster.sha256',root/'wide/first_release.json']:
 add(f,str(f.relative_to(root)))
for n in ['v2.12/release.json','v2.23/release.json','v2.26/solution.json','v2.24/public/roles.json','v2.25/public/prepare.json']:
 add(root.parent/n,'inputs/'+n)
env=dict(python=sys.version,packages={d.metadata['Name']:d.version for d in importlib.metadata.distributions() if d.metadata['Name']},modules={k:[m.__file__,sha(m.__file__)] for k,m in sys.modules.copy().items() if k.startswith('deep_pm.') and getattr(m,'__file__',None)})
info=dict(files=lines,commit='8e67c0a38c54f3f1cf2de026bb2ad79e05830727',env=env,entry='../v2.27/release.json')
p=bundle/'manifest.json'
if not p.exists():p.write_text(json.dumps(info,sort_keys=True))
assert json.loads(p.read_bytes())['files']==lines
print('bundle',len(lines),sum(r[0] for r in lines.values()),sha(p))
(v/'bundle.json').write_text(json.dumps(dict(files=len(lines),size=sum(r[0] for r in lines.values()),sha=sha(p))))
