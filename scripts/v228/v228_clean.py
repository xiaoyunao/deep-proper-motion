"""Three independent gates for two temporary footprints. No Git files or legacy science.
Only exact tar members of a compiler staging tree, empty intermediate assembly
and the redundant readout from the small attachment pilot qualify. SHA seals
are private, a second actor can inspect them before explicit --apply.
"""
import os,sys,time,json,subprocess,stat,hashlib,gzip,tarfile,re,fcntl,collections
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor as Pool
v=Path(os.environ['v']);b=v.parent
assert __debug__ and os.getenv('SLURM_JOB_ID') and b.resolve()==b and v.resolve()==v and v.name=='v2.28'
os.umask(0o077)
d=v/'cleanup';d.mkdir(exist_ok=True)
assert d.resolve()==d and not (d.stat().st_mode&0o077)
archive=Path(os.environ['DPM_ARCHIVE']).resolve()
def digest(data):return hashlib.sha256(data).hexdigest()
def sha(p):return digest(p.read_bytes())
def call(*a):return subprocess.check_output(a,text=True).strip()
def save(name,items):
 p=d/(name+'.json')
 with p.open('x') as fd:
  json.dump(items,fd,sort_keys=True);fd.flush();os.fsync(fd.fileno())
 with p.with_suffix('.sha256').open('x') as f:print(sha(p),file=f)
 print(name,len(items.get('items',{})),sha(p))
def load(n):
 p=d/(n+'.json')
 assert sha(p)==p.with_suffix('.sha256').read_text().strip()
 return json.loads(p.read_bytes())
def meta(p):
 s=p.lstat()
 return [s.st_dev,s.st_ino,s.st_mode,s.st_uid,s.st_nlink,s.st_mtime_ns,s.st_ctime_ns,s.st_size,s.st_blocks*512]
def pathcheck(p):
 assert p.is_absolute() and p.resolve()==p and b in p.parents
 info=meta(p)
 assert stat.S_ISREG(info[2]) and info[3]==os.getuid() and info[4]==1
 for parent in p.parents:
  assert not (parent/'.git').exists()
  s=parent.lstat()
  assert s.st_uid==os.getuid() and s.st_dev==info[0] and stat.S_ISDIR(s.st_mode)
  if parent==b:break
 return info
def exclusive(p):
 s=pathcheck(p)
 fd=os.open(p,os.O_RDONLY|os.O_NOFOLLOW)
 try:
  assert os.fstat(fd).st_ino==s[1]
  fcntl.flock(fd,fcntl.LOCK_EX|fcntl.LOCK_NB)
  z=sha(p)
  assert s==meta(p)
 finally:os.close(fd)
 return s+[z]
def slurm():
 queue=call('squeue','-h','-u',os.environ['USER'],'-o','%i|%j|%T')
 assert queue.startswith(os.environ['SLURM_JOB_ID']+'|dpm228-') and len(queue.splitlines())==1,queue
 old=call('sacct','-XnP','-S','2026-11-25','-E','2026-11-28','-o','jobid,state,jobname')
 assert not any('RUNNING' in r or 'PENDING' in r for r in old.splitlines())
 return [queue,len(old.splitlines()),digest(old.encode())]
def idle(paths):
 paths={str(b/key) for key in paths}
 for prefix in ('pip-install-','pip-unpack-'):
  assert all(prefix not in x for x in sys.path)
 check=subprocess.run(['lsof','-nP','-u',os.environ['USER'],'-Fn'],capture_output=True,text=True)
 assert check.returncode==0 and check.stdout
 assert not any(row[1:] in paths or any(name in row for name in ('pip-install-','pip-unpack-')) for row in check.stdout.splitlines() if row.startswith('n'))
 return [digest(check.stdout.encode()),digest(check.stderr.encode()),slurm()]
def allowed(k):
 return k=='v2.28/trial/private_mask.npy' or bool(re.fullmatch('v2[.]2/tmp/cc[A-Za-z0-9]{6}[.]s',k)) or bool(re.fullmatch(r'v2\.2/tmp/pip-install-[\w-]+/duckdb_[a-f0-9]{32}/duckdb_build/[a-zA-Z0-9_.+\-/]+',k) and '..' not in k)
def candidates():
 orig={}
 with gzip.open(v/'disk/candidate_scratch.gz','rt') as f:
  for row in f:
   x=json.loads(row);k=x[0]
   if k.startswith('v2.2/tmp/') and allowed(k) and (not k.endswith('.s') or x[6]==0):
    if not k.endswith('.s') and '/duckdb_build/' not in k:continue
    orig[k]=[x[3],x[4],x[1],x[2],x[5],x[8],x[9],x[6],x[7]]
 orig['v2.28/trial/private_mask.npy']=meta(v/'trial/private_mask.npy')
 return orig
def checkkey(k):
 assert allowed(k)
 return exclusive(b/k)
def quickseal():
 root=archive/'v2.27'
 from deep_pm.catalogue_v227 import Catalogue
 c=Catalogue(root/'release.json')
 assert c.signature=='2ff18ee3bab1cd3da56ba26ff2d546a1869c5ac5bed87e5dc3c867b1ca1ecffa'
 assert c.signature==sha(b/'v2.27/release.json')
 p,_,identity=json.loads((v/'trial/private_cold.json').read_text())['single']
 import numpy as np
 import pyarrow.parquet as pq
 z=c.query(physical_id=[identity],columns=['E','N','cov','response'])
 source=Catalogue(b/'v2.27/release.json')
 raw=pq.ParquetFile(source.bound(p)).read(columns=['physical_id','E','N','cov','response']).to_pandas()
 raw=raw[raw.physical_id==identity]
 assert len(raw)==len(z)==1
 for k in ['E','N','cov','response']:np.testing.assert_array_equal(z[k].iat[0],raw[k].iat[0])
 return [c.signature,len(c.checked),sha(c.bound(p))]
def first():
 orig=candidates()
 status=idle(orig)
 with Pool(4) as pool:items=dict(zip(orig,pool.map(checkkey,orig)))
 assert all(orig[k]==x[:-1] for k,x in items.items())
 assert len(set(tuple(x[:2]) for x in items.values()))==len(items)
 save('owner',dict(items=items,active=status,code=sha(Path(__file__)),time=call('date','-Is')))
def second():
 a=load('owner')
 items=a['items']
 rels={re.search('pip-install-[^/]+',k)[0] for k in items if '/pip-install-' in k}
 needles=[x.encode() for x in rels]+[b'trial/private_mask.npy',b'v2.2/tmp/cc']
 report={}
 for root in [archive/'recovery-8e67c0a',b/'v2.27',b/'v2.26',b/'v2.25',b/'v2.24',b/'v2.23',b/'v2.12',b/'v2.2',v]:
  for f in [*root.glob('*.json'),*root.glob('*.jsonl'),*(root/'run').glob('*.py'),*(root/'run').glob('*.sh')]:
   if f.name in ['v228_clean.py','private_audit.jsonl'] or f.is_symlink() or f.stat().st_size>64*2**20:continue
   data=f.read_bytes()
   assert not any(n in data for n in needles),f.name
   report[str(f)]=digest(data)
 assert all(not str(f).startswith(str(b/'v2.2/tmp')) for f in sys.path)
 import duckdb
 assert str(duckdb.__file__).startswith('/') and str(b/'v2.2/tmp') not in duckdb.__file__
 assert duckdb.sql('select 41+1').fetchone()==(42,)
 assert len(report)>100
 save('dependencies',dict(parent=sha(d/'owner.json'),evidence=report,engine=duckdb.__file__,seal=quickseal()))
def third():
 a=load('owner');t=load('dependencies')
 assert t['parent']==sha(d/'owner.json')
 recover={}
 matches=list((b/'v2.2/tmp').glob('pip-unpack-*/duckdb-1.3.2.tar.gz'))
 assert len(matches)==1
 path=matches[0]
 src=exclusive(path)
 with tarfile.open(path,'r:gz') as data:
  for x in data:
   if x.isfile() and '/duckdb_build/' in x.name:
    rel=x.name.partition('/')[2]
    assert rel not in recover
    content=data.extractfile(x).read()
    recover[rel]=[x.size,digest(content)]
 assert src==exclusive(path)
 twins=v/'pilot2/private_mask.npy'
 tmask=exclusive(twins)
 assert tmask[-1]==json.loads((v/'pilot2/checks.json').read_text())['aux_sha256']['raster']
 selected={};other=[]
 for k,info in a['items'].items():
  if '/pip-install-' in k:
   if recover.get('duckdb_build/'+k.split('/duckdb_build/')[1])!=info[-3::2]:
    other.append(k);continue
  elif k.endswith('.s'):
   assert info[-3]==0 and info[-1]==digest(bytes())
  else:assert info[-1]==tmask[-1] and info[:2]!=tmask[:2]
  selected[k]=info
 assert quickseal()==t['seal']
 save('restore',dict(items=selected,unverified=other,tar=str(path),origin=src,pilot=tmask,parent=sha(d/'dependencies.json')))
def space():
 quota=call('showquota','-B',os.environ['DPM_QUOTA_PROJECT'])
 p=re.search(r'pscratch\s*\|\s*([.0-9]+)B.*?%\s*\|\s*([.0-9]+)',quota)
 return [int(float(x)) for x in p.groups()]
def apply(expected):
 a=load('owner');z=load('dependencies');r=load('restore')
 assert expected==sha(d/'restore.json') and z['parent']==sha(d/'owner.json') and r['parent']==sha(d/'dependencies.json')
 assert a['code']==sha(Path(__file__)) and quickseal()==z['seal']
 assert exclusive(Path(r['tar']))==r['origin'] and exclusive(v/'pilot2/private_mask.npy')==r['pilot']
 current=idle(r['items'])
 for k,meta0 in r['items'].items():
  assert checkkey(k)==a['items'][k]==meta0
 save('before',dict(seals=[z['parent'],r['parent'],expected],idle=current,quota=space()))
 with (d/'removed.jsonl').open('x') as log:
  for k,meta0 in r['items'].items():
   p=b/k;assert allowed(k) and meta0==checkkey(k)
   fd=os.open(p.parent,os.O_RDONLY|os.O_DIRECTORY|os.O_NOFOLLOW)
   try:
    s=os.stat(p.name,dir_fd=fd,follow_symlinks=False)
    assert (s.st_dev,s.st_ino,s.st_ctime_ns,s.st_nlink)==(meta0[0],meta0[1],meta0[6],1)
    os.unlink(p.name,dir_fd=fd)
    print(json.dumps([k,*meta0]),file=log,flush=True)
   finally:os.close(fd)
  os.fsync(log.fileno())
 assert all(not (b/k).exists() for k in r['items'])
 assert quickseal()==z['seal']
 save('after',dict(log=sha(d/'removed.jsonl'),n=len(r['items']),logical=sum(y[-3] for y in r['items'].values()),allocated=sum(y[-2] for y in r['items'].values()),quota=space()))
if __name__=='__main__':
 if sys.argv[1]=='verify':
  for name,fn in [('owner',first),('dependencies',second),('restore',third)]:
   if not (d/(name+'.json')).exists():subprocess.run([sys.executable,'-Bu',__file__,name],check=True)
  r=load('restore')
  print('reconstructed',len(r['items']),len(r['unverified']),sum(x[-3] for x in r['items'].values()),sha(d/'restore.json'))
 elif sys.argv[1]=='--apply':apply(sys.argv[2])
 else:{'owner':first,'dependencies':second,'restore':third}[sys.argv[1]]()
