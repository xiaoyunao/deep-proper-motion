from pathlib import Path
import os,sys,json,time,gzip,stat,collections,concurrent.futures
b=Path(os.environ['b'])
v=Path(os.environ['v'])
def inspect(f):
 count=collections.defaultdict(lambda:[0,0,0,0,0]); shared=[]
 for row in gzip.open(f,'rt'):
  rel,mode,uid,dev,ino,links,size,blocks,mtime,*_=json.loads(row)
  if not stat.S_ISREG(mode):continue
  if links!=1:shared.append((dev,ino,blocks))
  p=rel.split('/')
  suffix=Path(p[-1]).suffix
  root='/'.join(p[:min(2,len(p)-1)]) if len(p)>1 else 'root'
  if len(p)>2 and p[0] in ['v1.7','v2.4','v2.6','v2.7']:root=p[0]+'/'+p[1]
  if not root.startswith('v') or (len(p)==2 and root.startswith('v')):root=p[0] if p[0].startswith('v') else 'other'
  a=count[root]
  a[0]+=1;a[1]+=size;a[2]+=blocks;a[3]+=links!=1;a[4]=max(a[4],mtime)
 return dict(count),shared
if __name__=='__main__':
 for p in ['home','scratch']:
  m=b/'v2.28'/('inventory_'+p)
  bins=collections.defaultdict(lambda:[0,0,0,0,0]);links=[]
  with concurrent.futures.ProcessPoolExecutor(4) as ex:
   for d,l in ex.map(inspect,sorted(m.glob('paths*.jsonl.gz'))):
    links.extend(l)
    for k,r in d.items():
     bins[k]=[sum(x) if i<4 else max(x) for i,x in enumerate(zip(bins[k],r))]
  print(p,len(bins),len(links))
  for k,a in sorted(bins.items(),key=lambda kv:-kv[1][2])[:20]:print(k,*a[:4])
  (v/(p+'-families.json')).write_text(json.dumps(bins))
