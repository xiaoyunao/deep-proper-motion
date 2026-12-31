"""Only disposable mirrors of preexisting, published data products; byte checks, no rendering."""
import sys,subprocess as sp,hashlib,os,stat,json,time
from pathlib import Path
from collections import Counter
tip="8dcc5ee352a476fb60d4f8458c313d7ee937b113"
stage=Path.cwd().resolve().parent/'dpm228'
root=Path.cwd().resolve()
repo=Path(sys.argv[2]).resolve();mode=sys.argv[1]
assert __debug__ and stage.parent==root.parent and root.name=='dpm229'
os.umask(0o077)
e=root/'mac';e.mkdir(exist_ok=True)
def sha(x):return hashlib.sha256(x).hexdigest()
def git(*a):return sp.check_output(['git',*a],cwd=repo)
assert git('remote','get-url','origin').strip().endswith(b'xiaoyunao/deep-proper-motion.git')
def put(k,x):
 with (e/k).open('x') as f:
  json.dump(x,f,sort_keys=True);f.flush();os.fsync(f.fileno())
 with (e/(k+'.seal')).open('x') as f:print(sha((e/k).read_bytes()),file=f)
def get(k):
 raw=(e/k).read_bytes()
 assert sha(raw)==(e/(k+'.seal')).read_text().strip()
 return json.loads(raw)
def free():
 s=os.statvfs(stage)
 return [s.f_bavail*s.f_frsize,s.f_favail]
def match(k):
 t=k.removeprefix('replay_closed/') if hasattr(k,'removeprefix') else k.split('replay_closed/')[-1]
 if t.startswith(('again1/','again2/')):t='figures/v228/'+Path(t).name
 assert t.startswith(('figures/v228/','results/summary/v228/')) and t.endswith(('.json','.gz','.csv','.png','.pdf'))
 assert '..' not in k and not k.startswith('/')
 return t
def check(k):
 p=stage/k
 assert p==p.resolve() and stage in p.parents
 s=p.lstat()
 assert s.st_uid==os.getuid() and s.st_nlink==1 and stat.S_ISREG(s.st_mode)
 for t in p.parents:
  if t==stage.parent:break
  assert t.stat().st_uid==os.getuid() and not t.stat().st_mode&0o022 and t.stat().st_dev==s.st_dev and not (t/'.git').exists()
 return [s.st_dev,s.st_ino,s.st_mtime_ns,s.st_ctime_ns,s.st_size,s.st_blocks*512,sha(p.read_bytes())]
def quiet():
 assert not list(stage.rglob('*.lock'))
 v=sp.run(['lsof','-nP','-Fn','+D',str(stage)],capture_output=True)
 assert v.returncode==1 and not v.stdout and not v.stderr,v.stderr[:150]
def verify():
 return sha(sp.check_output([sys.executable,'-B','check_v229.py',str(repo)],cwd=root))
if mode=='owner':
 quiet();data={}
 for p in sorted(stage.rglob('*')):
  if not p.is_file():continue
  k=str(p.relative_to(stage))
  try:t=match(k)
  except AssertionError:continue
  if (repo/t).is_file() and sha((repo/t).read_bytes())==sha(p.read_bytes()):data[k]=check(k)
 assert data
 put(mode,data)
 print('eligible',len(data),sum(r[-2] for r in data.values()))
elif mode=='links':
 paths=get('owner')
 for addr in [str(stage),str(stage)[8:]]:
  out=sp.run(['git','grep','-Fl',addr,tip,'--','*.py','*.sh','*.md','*.json','*.toml'],cwd=repo,capture_output=True)
  assert out.returncode==1,out.stdout[:120]
 for f in list(root.glob('*.py'))+list(root.glob('*.sh')):
  if f.name!='mac.py':assert b'dpm228/' not in f.read_bytes(),f.name
 for d in [repo,root,stage]:
  for f in d.rglob('*'):
   if f.is_symlink():assert not any(t in f.resolve().parents or f.resolve()==t for t in [stage/k for k in paths])
 put(mode,dict(source={k:match(k) for k in paths},seal=sha((e/'owner').read_bytes()),pre=verify()))
elif mode=='recover':
 data=get('owner');links=get('links')
 assert sha((e/'owner').read_bytes())==links['seal']
 for k,t in links['source'].items():
  buf=git('cat-file','blob',tip+':'+t)
  assert sha(buf)==data[k][-1]==sha((repo/t).read_bytes())
  if t.endswith('.json'):json.loads(buf)
 assert verify()==links['pre']
 put(mode,dict(n=len(data),seal=sha((e/'links').read_bytes()),anchor=tip))
elif mode=='apply':
 data=get('owner');links=get('links');r=get('recover')
 assert sha((e/'owner').read_bytes())==links['seal'] and sha((e/'links').read_bytes())==r['seal']
 assert len(data)==r['n'] and verify()==links['pre'] and set(data)==set(links['source'])
 for k,s in data.items():assert s==check(k) and s[-1]==sha((repo/match(k)).read_bytes())
 quiet()
 put('intent',dict(time=time.time(),gates=[sha((e/n).read_bytes()) for n in ['owner','links','recover']]))
 before=free()
 for k,s in data.items():
  assert check(k)==s and (stage/k).resolve()!=repo/match(k)
  p=stage/k;fd=os.open(p.parent,os.O_RDONLY|os.O_DIRECTORY|os.O_NOFOLLOW)
  try:
   assert os.stat(p.name,dir_fd=fd,follow_symlinks=False).st_ino==s[1]
   os.unlink(p.name,dir_fd=fd)
  finally:os.close(fd)
 after=free()
 for k,s in data.items():assert not (stage/k).exists() and s[-1]==sha((repo/match(k)).read_bytes())
 assert links['pre']==verify()
 res=dict(count=len(data),logical=sum(r[-3] for r in data.values()),allocated=sum(r[-2] for r in data.values()),before=before,after=after)
 put('applied',res);print(res)
else:raise ValueError(mode)
