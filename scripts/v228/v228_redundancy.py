"""Close the local restoration test and older redundant JSON copies. No recursive removals."""
import sys,subprocess,os,stat,json
from pathlib import Path
import v228_mac as gate
from v228_mac import h,sha,git,stale,active,record,read,anchor,snap
assert __debug__
mode=sys.argv[1]
root=Path.cwd().resolve()
gate.repo=Path(sys.argv[2]).resolve()
assert git('remote','get-url','origin').strip().endswith(b'xiaoyunao/deep-proper-motion.git')
assert (root/'mac-journal/after').is_file()
journal=root/'mac-journal'
gate.state=journal
old=read('restore')['restored']
gate.state=root/'mac-pass2'
gate.state.mkdir(exist_ok=True,mode=0o700)
roots={'stale':root.parent/'dpm227/safe','proof':root/'restore-mac'}
assert root.name=='dpm228' and root.parent==Path('/private/tmp')
mapping={'stale':{x+'.json':'results/summary/v227_'+x+'.json' for x in
  'nights audit parent production score wideplan groups split_cov ledger'.split()},'proof':{r:r for r in old}}
def key(k):return sha(gate.state/k)
def quiet():
 for d in roots.values():
  assert d.resolve()==d and d.is_dir() and not (d.parent/'.git').exists()
  gate.stage=d
  active()
def metadata(k,r):
 gate.stage=roots[k]
 return stale(gate.stage/r)
if mode=='owner':
 quiet()
 pairs={}
 for k,items in mapping.items():
  pairs[k]={r:metadata(k,r) for r,src in items.items()}
  assert all(z[-1]==sha(gate.repo/items[r]) for r,z in pairs[k].items())
 record(mode,dict(inputs=pairs))
elif mode=='links':
 files=read('owner')['inputs'];proof={}
 for k,items in mapping.items():
  for label in [str(roots[k]),str(roots[k])[8:]]:
   res=subprocess.run(['git','grep','-lF',label,anchor,'--','*.py','*.json','*.sh','*.md'],cwd=gate.repo,capture_output=True)
   assert res.returncode==1
  for r,src in items.items():
   assert sha(gate.repo/src)==files[k][r][-1]
   proof[src]=sha(gate.repo/src)
 for p in (root/'mac-journal').glob('*.sha256'):
  assert sha(p.with_suffix(''))==p.read_text().strip()
 record(mode,dict(files=proof,previous=key('owner'),sealed=sha(journal/'postcheck')))
elif mode=='independent':
 assert read('links')['previous']==key('owner')
 for name,dig in read('links')['files'].items():
  blob=git('cat-file','blob',anchor+':'+name)
  assert h(blob)==dig
  if name.endswith('.json'):json.loads(blob)
 record(mode,dict(n=len(read('links')['files']),previous=key('links')))
elif mode=='apply':
 owners=read('owner')['inputs']
 assert key('links')==read('independent')['previous'] and key('owner')==read('links')['previous']
 assert not (gate.state/'before').exists()
 quiet()
 for k,items in mapping.items():
  for r,src in items.items():
   assert metadata(k,r)==owners[k][r] and read('links')['files'][src]==sha(gate.repo/src)
 record('before',dict(tests=[key(n) for n in ('owner','links','independent')]))
 before=snap()
 for k,items in mapping.items():
  for r,src in items.items():
   p=roots[k]/r
   assert metadata(k,r)==owners[k][r] and owners[k][r][-1]==sha(gate.repo/src)
   fd=os.open(p.parent,os.O_RDONLY|os.O_DIRECTORY|os.O_NOFOLLOW)
   try:
    assert os.stat(p.name,dir_fd=fd,follow_symlinks=False).st_ino==owners[k][r][1]
    os.unlink(p.name,dir_fd=fd)
   finally:os.close(fd)
 after=snap()
 assert all(not (roots[k]/r).exists() and sha(gate.repo/src)==owners[k][r][-1] for k,items in mapping.items() for r,src in items.items())
 totals={k:[len(t),sum(z[-3] for z in t.values()),sum(z[-2] for z in t.values())] for k,t in owners.items()}
 doc=dict(before=before,after=after,totals=totals,previous=key('before'))
 record('after',doc);print(doc)
else:raise ValueError(mode)
