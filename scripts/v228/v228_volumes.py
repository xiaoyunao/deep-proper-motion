"""Private, project-limited, read-only inventory. Publish only aggregate version sums."""
from pathlib import Path
import subprocess,sys,os,json,time,stat,hashlib,gzip,re,csv
from collections import defaultdict
def category(p):
 if p=='v2.27':return 'signed T, index, readout and unique visit replay'
 if p=='v2.28':return 'validation, restore and audit'
 if p in ['v2.12','v2.23','v2.26']:return 'signed parent, role and network dependencies'
 if re.fullmatch(r'v[0-9]+[.][0-9]+',p):return 'historical data, decisions and inputs'
 return 'cross-version inputs, working tree or runtime'
def group(n):
 if n.split('/')[0] in ('results','figures','reports','docs','src','scripts','tests'):
  m=re.search(r'(?:^|[/_])v(\d+)(?:\.(\d+))?(?=$|[_./])',n)
  if m:
   code=''.join(a for a in m.groups() if a)
   if len(code)>1:return 'v'+code[0]+'.'+code[1:]
 return 'other'
def save(p,s):
 with p.open('x') as f:json.dump(s,f,sort_keys=True)
 print(p.name,hashlib.sha256(p.read_bytes()).hexdigest())
def inventory_mac(dest,repo):
 repo=repo.resolve()
 assert subprocess.check_output(['git','remote','get-url','origin'],cwd=repo).strip().endswith(b'xiaoyunao/deep-proper-motion.git')
 here=Path.cwd().resolve()
 old=here.parent/'dpm227'
 assert (old/'task.md').is_file() and b'v2.27' in (old/'task.md').read_bytes()
 roots={'mac_repo':repo,'mac_staging_prior':old,'mac_current':here,'mac_original':Path.home()/'Desktop/Proper_Motion_v228_RunKit.zip'}
 assert hashlib.sha256(roots['mac_original'].read_bytes()).hexdigest()=='96e281d848a8385800c1f1e91f1dbf50c4ac817fe10b0f2918a35977f0982cad'
 for tag,r in roots.items():
  t=defaultdict(lambda:[0]*6);ids=set()
  with gzip.open(dest/(tag+'.gz'),'xt') as fp:
   for p in r.rglob('*') if r.is_dir() else [r]:
    if p.is_relative_to(dest) if hasattr(p,'is_relative_to') else (dest in p.parents):continue
    rel=str(p.relative_to(r))
    st=p.lstat();ident=st.st_dev,st.st_ino
    if ident in ids:continue
    ids.add(ident)
    print(json.dumps([rel,st.st_size,st.st_blocks*512,*ident,st.st_mtime_ns,st.st_atime_ns]),file=fp)
    a=t[group(rel)]
    a[0]+=st.st_blocks*512;a[1]+=st.st_size;a[2]+=1;a[3]+=stat.S_ISREG(st.st_mode)
    a[4]=max(a[4],st.st_mtime_ns);a[5]=max(a[5],st.st_atime_ns)
  save(dest/(tag+'.json'),t)
def inventory_remote(dest,root):
 for name in ['scratch','home','archive']:
  d=root/('inventory_'+name)
  x=json.loads((d/'inventory.json').read_bytes());assert not x['errors']
  t=defaultdict(lambda:[0]*6); candidates=0
  seen=set();n=0
  with gzip.open(dest/('candidate_'+name+'.gz'),'xt') as fp:
   for file in sorted(d.glob('paths*.jsonl.gz')):
    for line in gzip.open(file,'rt'):
     rel,mode,uid,dev,ino,multi,size,blocks,mtime,*_=json.loads(line)
     n+=1;reg=stat.S_ISREG(mode)
     if multi>1 and not stat.S_ISDIR(mode):
      if (dev,ino) in seen:continue
      seen.add((dev,ino))
     key=rel.split('/')[0]
     if not re.fullmatch(r'v[0-9]+[.][0-9]+',key):key='other'
     a=t[key]
     a[0]+=blocks;a[1]+=size;a[2]+=1;a[3]+=reg;a[4]=max(a[4],mtime)
     if not reg:continue
     if key=='v2.27' and rel.endswith('/visits.parquet'):a[5]+=size
     if rel.endswith(('.tmp','.part','.pyc','.partial','.png','.pdf')) or '/tmp/' in rel:
      candidates+=1;fp.write(line)
  assert n==x['total'][3] and [sum(a[j] for a in t.values()) for j in range(3)]==x['total'][:3]
  print(name,x['total'],candidates,t['v2.27'])
  save(dest/('nersc_'+name+'.json'),t)
def main():
 job=sys.argv[1];dest=Path(sys.argv[2]).resolve()
 dest.mkdir(exist_ok=False,mode=0o700)
 if job=='mac':inventory_mac(dest,Path(sys.argv[3]))
 else:inventory_remote(dest,Path(os.environ['v']))
if __name__=='__main__':main()
