"""Exact private whitelist, three serialized gates. Never deletes an input tarball or a signed output."""
import fcntl,gzip,hashlib,json,os,subprocess,stat,tarfile,sys,time,re
from pathlib import Path
import numpy as np
assert __debug__ and os.getenv('SLURM_JOB_ID')
os.umask(0o077)
b=Path(os.environ['b']);u=b/'v2.28';v=b/'v2.29'
arc=Path(os.environ['DPM_ARCHIVE']).resolve()
d=v/'gates';d.mkdir(exist_ok=True)
assert b==b.resolve() and b.name=='deep-proper-motion' and v.resolve()==v and d.resolve()==d
jobs=[64269695,64269924]
temps=['v2.28/cold.64269695.tmp','v2.28/cold_runtime.64269695.tmp','v2.28/cold_runtime.64269924.tmp']
def call(*args):return subprocess.check_output(args,text=True).strip()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rec(g,x):
 p=d/g
 with p.open('x') as f:
  json.dump(x,f,sort_keys=True);f.flush();os.fsync(f.fileno())
 with (d/(g+'.seal')).open('x') as f:print(sha(p),file=f)
 print(g,sha(p),len(x.get('items',{})))
def get(g):
 assert sha(d/g)==(d/(g+'.seal')).read_text().strip()
 return json.loads((d/g).read_bytes())
def checked(p):
 assert b in p.parents and p.resolve()==p
 s=p.lstat()
 assert s.st_nlink==1 and s.st_uid==os.getuid() and stat.S_ISREG(s.st_mode) and s.st_size<1<<27
 for q in p.parents:
  y=q.lstat()
  assert stat.S_ISDIR(y.st_mode) and y.st_dev==s.st_dev and y.st_uid==s.st_uid and not (q/'.git').exists()
  if q==b:break
 with p.open('rb') as h:
  fcntl.flock(h,fcntl.LOCK_EX|fcntl.LOCK_NB)
  sig=sha(p)
  def stable(t):return (t.st_dev,t.st_ino,t.st_uid,t.st_gid,t.st_mode,t.st_nlink,t.st_mtime_ns,t.st_ctime_ns,t.st_size,t.st_blocks)
  assert stable(os.fstat(h.fileno()))==stable(s)==stable(p.lstat())
 return [s.st_dev,s.st_ino,s.st_mode,s.st_mtime_ns,s.st_ctime_ns,s.st_size,s.st_blocks*512,sig]
def activity(paths):
 states=call('sacct','-XnP','-j',','.join(map(str,jobs)),'-o','jobid,state,workdir%240')
 assert len(states.splitlines())==2
 for r in states.splitlines():
  j,state,wd=r.split('|');assert int(j) in jobs and state in ('FAILED','COMPLETED') and str(u) in wd
 queue=call('squeue','-hu',os.environ['USER'],'-o','%i|%j|%T|%Z')
 assert os.environ['SLURM_JOB_ID'] in queue
 for line in queue.splitlines():
  i,j,state,wd=line.split('|')
  if i!=os.environ['SLURM_JOB_ID']:assert wd.startswith(os.environ.get('DPM_VERIFIED_OTHER_PREFIX') or '<no-project-excluded>') and 'dpm' not in j
 st=subprocess.run(['lsof','-nP','-u',os.environ['USER'],'-Fn'],capture_output=True,text=True)
 assert st.returncode==0 and st.stdout
 opened=set(s[1:] for s in st.stdout.splitlines() if s.startswith('n'))
 assert not opened.intersection(str(b/r) for r in paths)
 assert not any('pip-install-' in x for x in opened)
 for p in { (b/k).parent for k in paths }:
  assert not any(t.name.endswith('.lock') and t.stat().st_size for t in p.glob('*.lock'))
 return dict(slurm=queue,term=states,lsof=hashlib.sha256(st.stdout.encode()).hexdigest(),timestamp=time.time())
def valid(r):
 return r in temps or (re.fullmatch(r'v2\.2/tmp/pip-install-[a-zA-Z0-9_-]+/duckdb_[0-9a-f]{32}/[a-zA-Z0-9_+./-]+',r) and '..' not in r and '/.git/' not in r and '/build/' not in r)
def seal():
 from deep_pm.catalogue_v227 import Catalogue
 import pyarrow.parquet as pq
 c=Catalogue(arc/'v2.27/release.json')
 assert c.signature==sha(b/'v2.27/release.json')=='2ff18ee3bab1cd3da56ba26ff2d546a1869c5ac5bed87e5dc3c867b1ca1ecffa'
 p,_,identity=json.loads((u/'trial/private_cold.json').read_bytes())['single']
 z=c.query(physical_id=[identity],columns=['E','N','cov','response'])
 source=Catalogue(b/'v2.27/release.json')
 raw=pq.ParquetFile(source.bound(p)).read(columns=['physical_id','E','N','cov','response']).to_pandas()
 raw=raw[raw.physical_id==identity]
 assert len(raw)==len(z)==1
 for key in ['E','N','cov','response']:np.testing.assert_array_equal(z[key].iat[0],raw[key].iat[0])
 assert sha(u/'cold.json')==sha(u/'cold_after.json')==sha(v/'cold-64272748.json')=='f0f938a46dd9d9deff82ffff8561a6a6980242709deecd91b8652b0a85429be6'
 return c.signature
def owner():
 items={r:checked(b/r) for r in temps}
 for f in (b/'v2.2/tmp').glob('pip-install-*/duckdb_*'):
  if f.resolve()!=f:continue
  for p in f.rglob('*'):
   r=str(p.relative_to(b))
   if p.is_file() and valid(r) and not p.is_symlink() and p.stat().st_nlink==1:
    items[r]=checked(p)
 assert len(set(tuple(x[:2]) for x in items.values()))==len(items)
 rec('owner',dict(items=items,activity=activity(items),root=str(b),code=sha(Path(__file__))))
def links():
 items=get('owner')['items']
 needles={q.encode() for q in temps}|{r.split('/')[2].encode() for r in items if r not in temps}
 assert not any(str(b/'v2.2/tmp') in str(t) for t in sys.path)
 import duckdb
 assert str(b/'v2.2/tmp') not in duckdb.__file__ and duckdb.sql('select 41+1').fetchone()==(42,)
 for tag in ['scratch','home']:
  refs=json.load(gzip.open(v/'storage'/(tag+'.json.gz'),'rt'))[1]
  for link,t in refs:
   assert not any(n in str(t).encode() for n in needles)
 report={};hits=[]
 for w in [b,*b.glob('v[012].*'),arc/'recovery-8e67c0a',Path.home()/'projects/deep-proper-motion']:
  if w.is_symlink() or not w.is_dir():continue
  for f in [*w.glob('*.json'),*(w/'run').glob('*.py'),*(w/'run').glob('*.sh'),*w.glob('*.toml'),*(w/'run').glob('*.toml')]:
   if f==Path(__file__).resolve() or f.is_symlink() or f.stat().st_size>64*2**20:continue
   buf=f.read_bytes()
   if any(n in buf for n in needles):hits.append(str(f))
   report[str(f)]=hashlib.sha256(buf).hexdigest()
 assert len(report)>100 and not hits, hits[:5]
 rec('links',dict(input=sha(d/'owner'),count=len(report),checked=report,duckdb=duckdb.__file__,seal=seal()))
def restore():
 items=get('owner')['items'];assert get('links')['input']==sha(d/'owner')
 src=list((b/'v2.2/tmp').glob('pip-unpack-*/duckdb-1.3.2.tar.gz'));assert len(src)==1
 pin=checked(src[0]);record={}
 with tarfile.open(src[0],'r:gz') as ar:
  for p in ar:
   if p.isfile() and p.name.startswith('duckdb-1.3.2/'):
    r=p.name.partition('/')[2]
    assert r not in record
    record[r]=[p.size,hashlib.sha256(ar.extractfile(p).read()).hexdigest()]
 assert pin==checked(src[0])
 # The two failed zero-byte write buffers carry no evidence. Both jobs' logs and final receipt stay.
 assert all((u/(str(i)+'.log')).is_file() for i in jobs)
 assert get('links')['seal']==seal()
 out={}
 for k,s in items.items():
  assert valid(k)
  if k in temps:
   expected=[0,hashlib.sha256(b'').hexdigest()] if k in temps[:2] else [(u/'cold.json').stat().st_size,sha(u/'cold.json')]
  else:expected=record.get('/'.join(k.split('/')[4:]))
  if expected==s[-3::2]:out[k]=s
 rec('recovered',dict(input=sha(d/'links'),source=str(src[0]),proof=pin,items=out,rejected=len(items)-len(out)))
def quota():
 return call('showquota','-B',os.environ['DPM_QUOTA_PROJECT'])
def apply():
 r=get('recovered');m=r['items']
 assert r['input']==sha(d/'links') and get('links')['input']==sha(d/'owner') and get('owner')['code']==sha(Path(__file__))
 assert checked(Path(r['source']))==r['proof']
 assert sys.argv[2]==sha(d/'recovered') and seal()==get('links')['seal']
 for k,s in m.items():assert valid(k) and checked(b/k)==s
 st=activity(m)
 rec('before',dict(activity=st,pre=quota(),input=sha(d/'recovered')))
 with (d/'removed').open('x') as log:
  for k,s in m.items():
   p=b/k;assert checked(p)==s
   fd=os.open(p.parent,os.O_RDONLY|os.O_DIRECTORY|os.O_NOFOLLOW)
   try:
    q=os.stat(p.name,dir_fd=fd,follow_symlinks=False)
    assert (q.st_dev,q.st_ino,q.st_nlink,q.st_ctime_ns)==(s[0],s[1],1,s[4])
    os.unlink(p.name,dir_fd=fd)
    print(k,file=log,flush=True)
   finally:os.close(fd)
 after=quota()
 assert all(not (b/k).exists() for k in m)
 total=dict(files=len(m),allocated=sum(s[-2] for s in m.values()),logical=sum(s[-3] for s in m.values()),retained=r['rejected'])
 assert seal()==get('links')['seal'] and checked(Path(r['source']))==r['proof']
 rec('after',dict(result=total,post=after,receipt=sha(d/'removed')))
 print(total)
if __name__=='__main__':
 mode=sys.argv[1]
 if mode in ['owner','links','restore']:
  key='recovered' if mode=='restore' else mode
  if not (d/key).exists():globals()[mode]()
  else:get(key)
 elif mode=='apply':apply()
 else:raise ValueError(mode)
