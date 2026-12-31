"""Stage a verified signed query tree to an owner-only second filesystem, resume by digest."""
import sys,os,stat,hashlib,json,concurrent.futures,time
from pathlib import Path
from v228_archive import records,inspect_file,private_root,read_plan,check,stamp
import pyarrow.parquet as pq
v=Path(os.environ['v'])
root=v.parent/'v2.27'
area=Path(os.environ['DPM_ARCHIVE']).resolve(strict=True).parent
assert area/'deep-proper-motion'==Path(os.environ['DPM_ARCHIVE']).resolve()
assert area.owner()==os.environ['USER'] and not area.stat().st_mode&0o077
assert root.stat().st_dev!=area.stat().st_dev
out=area/'deep-proper-motion'/'v2.27'
for p in [out.parent,out]:
 p.mkdir(mode=0o700,exist_ok=True)
 assert p.resolve()==p and p.owner()==os.environ['USER'] and not p.stat().st_mode&0o077
plan=json.loads((v/'source.json').read_text())
doc=json.loads(plan['release'])
rows=records(plan['release'].encode())
nmap={s['path']:s['n'] for s in doc['parts'].values()}
def copy_verify(row):
 rel,sign,size=row
 src=root/rel; dst=out/rel
 assert src.resolve()==src and dst.resolve()==dst
 dst.parent.mkdir(exist_ok=True,parents=True,mode=0o700)
 for part in [dst.parent,*dst.parent.parents]:
  assert part.owner()==os.environ['USER'] and not part.stat().st_mode&0o077
  if part==out:break
 st=src.stat()
 assert stat.S_ISREG(st.st_mode) and st.st_nlink==1 and st.st_size==size
 tmp=dst.with_name('.'+dst.name+'.'+os.environ['SLURM_JOB_ID'])
 if not dst.exists():
  h=hashlib.sha256()
  with open(src,'rb') as inp,open(tmp,'xb') as f:
   for chunk in iter(lambda:inp.read(4194304),b''):
    h.update(chunk);f.write(chunk)
   f.flush();os.fsync(f.fileno())
  assert h.hexdigest()==sign and stamp(st)==stamp(src.stat())
  assert not dst.exists()
  tmp.rename(dst)
 else:
  with private_root(root) as fd:assert inspect_file(fd,rel,'hash',size)[1]==sign
 with private_root(out) as fd:
  dest,actual=inspect_file(fd,rel,'hash',size)
  assert actual==sign and dest!=(st.st_dev,st.st_ino)
 if rel in nmap:
  assert pq.ParquetFile(src).metadata.num_rows==nmap[rel]==pq.ParquetFile(dst).metadata.num_rows
 return [rel,sign,size,stamp(st),stamp(dst.stat())]
if __name__=='__main__':
 sample=sys.argv[1]=='pilot'
 now=time.time()
 with open(v/(sys.argv[1]+os.environ['SLURM_JOB_ID']+'.copy'),'x') as f,concurrent.futures.ThreadPoolExecutor(max_workers=min(12,int(os.getenv('NCPU')))) as pool:
  n=0
  for i,r in enumerate(pool.map(copy_verify,rows[:10]+rows[-2:] if sample else rows),1):
   print(json.dumps(r),file=f,flush=True);n+=r[2]
   if i%100==0:print(i,n,time.time()-now)
  print('verified',i,n,time.time()-now)
