"""Private stale figure/aggregate staging duplicates. Use separate invocations for each gate."""
import hashlib,json,os,re,stat,subprocess,sys
from pathlib import Path
anchor="8e67c0a38c54f3f1cf2de026bb2ad79e05830727"
os.umask(0o077)
def h(b):return hashlib.sha256(b).hexdigest()
def sha(p):return h(p.read_bytes())
def git(*args):
 return subprocess.check_output(['git',*args],cwd=repo)
def stale(p):
 s=p.lstat()
 assert p.resolve()==p and stat.S_ISREG(s.st_mode) and s.st_uid==os.getuid() and s.st_nlink==1
 for d in p.parents:
  if d==stage.parent:break
  a=d.lstat()
  assert a.st_uid==s.st_uid and a.st_dev==s.st_dev and not a.st_mode & 0o022 and not (d/'.git').exists()
 return [s.st_dev,s.st_ino,s.st_mtime_ns,s.st_ctime_ns,s.st_size,s.st_blocks*512,sha(p)]
def snap():
 s=os.statvfs(stage)
 return [s.f_bavail*s.f_frsize,s.f_favail]
def active():
 assert not (stage/'.git').exists()
 p=subprocess.run(['lsof','-nP','-Fn','+D',str(stage)],capture_output=True)
 assert p.returncode==1 and not p.stdout and not p.stderr,(p.stdout[:200],p.stderr[:200])
 assert not list(stage.rglob('*.lock'))
def record(k,data):
 p=state/k
 with p.open('x') as f:json.dump(data,f,sort_keys=True);f.flush();os.fsync(f.fileno())
 with p.with_suffix('.sha256').open('x') as f:print(sha(p),file=f)
def read(k):
 p=state/k
 assert sha(p)==p.with_suffix('.sha256').read_text().strip()
 return json.loads(p.read_text())
def eligible(rel):
 return (rel.startswith('results/summary/v22') or rel.startswith('figures/v227/')) and rel.endswith(('.csv','.gz','.png','.pdf','.json'))
if __name__=='__main__':
 phase=sys.argv[1];repo=Path(sys.argv[2]).resolve();stage=Path(sys.argv[3]);work=Path.cwd().resolve()
 assert stage.name=='dpm227' and stage.parent==work.parent and stage.resolve()==stage and stage.parent.name=='tmp'
 assert git('remote','get-url','origin').strip().endswith(b'xiaoyunao/deep-proper-motion.git')
 state=work/'mac-journal';state.mkdir(exist_ok=True)
 if phase=='owner':
  active()
  paths={}
  for p in sorted(stage.rglob('*')):
   k=str(p.relative_to(stage))
   if p.is_file() and eligible(k) and (repo/k).is_file() and sha(p)==sha(repo/k):
    paths[k]=stale(p)
  assert paths
  record(phase,dict(paths=paths,base=anchor,volume=snap()))
  print('exact staging data',len(paths),sum(v[-2] for v in paths.values()))
 elif phase=='dependencies':
  manifest=read('owner')['paths']
  refs=set(git('ls-tree','-r','--name-only',anchor).decode().splitlines())
  assert set(manifest)<=refs
  for root in [str(stage),str(stage).replace('/private','')]:
   chk=subprocess.run(['git','grep','-F','-l',root,anchor,'--','*.py','*.sh','*.md','*.toml','*.json'],cwd=repo)
   assert chk.returncode==1
  for p in [*work.glob('v228*.py'),*work.glob('v228*.sh')]:
   if p.name!='v228_mac.py': assert str(stage).encode() not in p.read_bytes()
  record(phase,dict(parent=sha(state/'owner'),tip=git('rev-parse',anchor).decode(),paths={r:sha(repo/r) for r in manifest}))
 elif phase=='restore':
  ref=read('dependencies')
  assert ref['parent']==sha(state/'owner')
  loc=work/'restore-mac';loc.mkdir()
  sub=subprocess.run(['git','archive',anchor,'--',*ref['paths']],cwd=repo,check=True,capture_output=True)
  subprocess.run(['tar','-xf','-','-C',str(loc)],input=sub.stdout,check=True)
  proof={}
  for r,sig in ref['paths'].items():
   p=loc/r
   assert sig==sha(p)==sha(repo/r)==read('owner')['paths'][r][-1] and p.stat().st_ino!=(stage/r).stat().st_ino
   proof[r]=sig
  assert not list(loc.rglob('*.lnk'))
  record(phase,dict(restored=proof,parent=sha(state/'dependencies')))
 elif phase=='apply':
  p=read('owner')['paths'];d=read('dependencies');t=read('restore')
  assert d['parent']==sha(state/'owner') and t['parent']==sha(state/'dependencies')
  assert set(p)==set(d['paths']) and d['paths']==t['restored']
  assert not (state/'after').exists()
  for r,x in p.items():
   assert eligible(r) and stale(stage/r)==x and sha(repo/r)==sha(work/'restore-mac'/r)==x[-1]
  active()
  record('before',dict(time=subprocess.check_output(['date','-Iseconds']).decode(),gate=[sha(state/k) for k in ('owner','dependencies','restore')]))
  before=snap()
  for r,x in p.items():
   path=stage/r;assert stale(path)==x
   fd=os.open(path.parent,os.O_RDONLY|os.O_DIRECTORY|os.O_NOFOLLOW)
   try:
    assert os.stat(path.name,dir_fd=fd,follow_symlinks=False).st_ino==x[1]
    os.unlink(path.name,dir_fd=fd)
   finally:os.close(fd)
  after=snap()
  for r,x in p.items():assert not (stage/r).exists() and sha(repo/r)==x[-1]==sha(work/'restore-mac'/r)
  result=dict(verified=len(p),allocated=sum(x[-2] for x in p.values()),logical=sum(x[-3] for x in p.values()),before=before,after=after,proof=sha(state/'before'))
  record('after',result);print(result)
