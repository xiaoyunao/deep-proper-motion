"""Partition earlier protected inventory by product and retain exact overlap evidence."""
from storage import *
from deep_pm.io import digest
top=['v2.4','v2.6','v1.7','v2.7']
def breakdown(p):
 t=defaultdict(Counter);links=[];other=Counter()
 for z in gzip.open(p,'rt'):
  rel,mode,uid,dev,ino,link,size,alloc,mtime,ctime,l,r,_=json.loads(z)
  if not rel.startswith(('v2.4/','v2.6/','v1.7/','v2.7/')):continue
  k=rowgroup(rel)
  if k.endswith('/other') or k.endswith('/parquet'):
   name=rel.rsplit('/',1)[-1]
   if name.endswith('.csv'):
    kind='csv'
    for part in ['nsc_object','nsc_chip','nsc_exposure','sdss','nsc','gaia','galaxy','xiao']:
     if name.startswith(part):kind=part+'-csv';break
   elif k.endswith('/parquet'):
    kind='partition'
    if k.startswith('v2.6/wide-owners') or k.startswith('v2.6/identity'):
     sub=rel.split('/')[2]
     if sub in ('input','admitted','pre','post','index','owners','edges','resolved','claims','boundary','output','reduce','members','map'):kind=sub
   elif stat.S_ISDIR(mode):kind='directories'
   elif l:kind='symlink'
   elif name.endswith(('.gz','.bz2','.xz','.lz4','.zst','.tgz')):kind='compressed'
   else:
    ext=name.rsplit('.',1)[-1].lower()
    kind=ext if ext in ['npz','npy','parquet','json','fits','csv','log','txt','feather','fits.fz','db','sqlite','yaml','dat'] else 'misc'
   k+='/'+kind
  c=t[k];c['items']+=1
  if stat.S_ISREG(mode):c['files']+=1
  c['logical_path']+=size
  if link>1 and not stat.S_ISDIR(mode):
   links.append((dev,ino,k,rel,size,alloc));c['linked']+=1;continue
  c['logical']+=size;c['allocated']+=alloc
 return dict(t),links
def main():
 data=defaultdict(Counter);seen=set();links=[]
 with ProcessPoolExecutor(6) as ex:
  for rows,l in ex.map(breakdown,sorted((u/'inventory_scratch').glob('paths*.jsonl.gz'))):
   for k,c in rows.items():data[k].update(c)
   links+=l
 for dev,ino,k,rel,size,alloc in sorted(links):
  if (dev,ino) not in seen:data[k].update(logical=size,allocated=alloc);seen.add((dev,ino))
 df=pd.DataFrame.from_dict({k:dict(c) for k,c in data.items()},orient='index').fillna(0).astype('int64')
 df.index.name='family'
 old=pd.read_csv(v/'storage/scratch.csv',index_col=0)
 rows=[]
 for vs in top:
  sub=df[df.index.str.startswith(vs+'/')].sort_values('allocated',ascending=False)
  expected=old[old.index.str.startswith(vs+'/')].allocated.sum()
  print(vs,sub.allocated.sum(),expected,sub['items'].sum(),sub.nlargest(6,'allocated').allocated.to_dict())
  keep=(sub.allocated.cumsum()-sub.allocated)<sub.allocated.sum()*.97
  keep|=sub['items']>=sub['items'].sum()*.01
  tmp=sub.loc[keep].copy()
  tmp.loc[vs+'/rest']=sub[~keep].sum()
  rows.append(tmp)
 df.to_csv(v/'storage/family.csv')
 pd.concat(rows).to_csv(v/'public/00_family.csv')
if __name__=='__main__':main()
