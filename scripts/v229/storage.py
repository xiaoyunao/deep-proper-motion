"""Decompose the original audited path records; preserve every shared inode."""
import os,stat,json,gzip,hashlib,re
from collections import Counter,defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import pandas as pd
b=Path(os.environ['b']);v=Path(os.environ['v']);u=b/'v2.28'
def rowgroup(p):
 ps=p.split('/')
 if len(ps)==1:return 'top'
 if ps[0] not in ['v2.4','v2.6','v2.7','v1.7']:return ps[0] if re.fullmatch('v[.0-9]+',ps[0]) else 'other'
 name=ps[0]+'/'+ps[1]
 if len(ps)==2 or name not in selected:return ps[0]+'/other'
 if ps[1] in ('joint','main-production') and len(ps)>3 and ps[2] in ('origins','sources','registration','members','assessment','reference','graph','seams','partitions','held'):name+='/'+ps[2]
 if p.endswith('/detections.csv'):return name+'/detections'
 if p.endswith('.ledger.parquet'):return name+'/ledger'
 if p.endswith('.parquet'):return name+'/parquet'
 if p.endswith('.fits') or p.endswith('.fits.gz'):return name+'/fits'
 if p.endswith(('.tar','.tar.zst','.tar.gz')):return name+'/tar'
 if p.endswith(('.json','.json.gz','.jsonl')):return name+'/records'
 if p.endswith(('.npy','.npz')):return name+'/arrays'
 return name+'/other'
selected=set('v2.4/intake v2.4/revisions v2.4/joint v2.6/wide-owners v2.6/identity v2.6/incremental v2.6/boundary v1.7/wide-allband-inputs v1.7/future-intake v1.7/next-intake v1.7/cached-inputs v2.7/main-production'.split())
def one(p):
 by=defaultdict(Counter);linked=[];names=Counter();duplicate=[];links=[]
 for line in gzip.open(p,'rt'):
  row=json.loads(line)
  rel,mode,uid,dev,ino,link,size,alloc,mtime,ctime,symlink,target,_=row
  if symlink:links.append((rel,target))
  k=rowgroup(rel)
  if 'home' in p.parent.name:k='home/'+rel.split('/')[0] if '/' in rel else 'home/top'
  a=by[k];a['entries']+=1
  if stat.S_ISDIR(mode):a['directories']+=1
  if stat.S_ISREG(mode):
   a['files']+=1
   if link>1:linked.append((dev,ino,k,rel,size,alloc));a['shared']+=1
   if rel.endswith(('.part','.partial','.tmp','.temp','.tar.gz','.whl')) or 'pip-unpack-' in rel:
    names[(k,rel.rsplit('.',1)[-1][:12])]+=alloc;duplicate.append(row)
  if link>1 and not stat.S_ISDIR(mode):continue
  a['logical']+=size;a['allocated']+=alloc
 return dict(by),linked,names,duplicate,links
if __name__=='__main__':
 assert __debug__ and os.environ.get('SLURM_JOB_ID')
 for tag in ['scratch','home']:
  root=u/('inventory_'+tag);src=json.loads((root/'inventory.json').read_bytes());assert not src['errors']
  counts=defaultdict(Counter);links=[];batches=[];sym=[];names=Counter()
  with ProcessPoolExecutor(5) as ex:
   for by,l,j,d,s in ex.map(one,sorted(root.glob('paths*.jsonl.gz'))):
    for k,c in by.items():counts[k].update(c)
    links+=l;names.update(j);batches+=d;sym+=s
  seen=set()
  for dev,ino,k,rel,size,alloc in sorted(links):
   if (dev,ino) not in seen:
    counts[k].update(logical=size,allocated=alloc);seen.add((dev,ino))
  with gzip.open(v/'storage'/(tag+'.json.gz'),'wt') as fd:json.dump([batches,sym,links],fd)
  z=pd.DataFrame.from_dict({k:dict(m) for k,m in counts.items()},orient='index').fillna(0).astype('int64')
  print(tag,z.sum().to_dict(),src['total'],len(batches),len(sym),names.most_common(6))
  z.sort_values('allocated',ascending=False).to_csv(v/'storage'/(tag+'.csv'))
  print(z.nlargest(5,'allocated').to_string())
  print('eligible for inspection',[(row[0][:66],row[7]) for row in sorted(batches,key=lambda r:-r[7])[:8]])
