"""Transfer only signed private readback witnesses after archival. No changing the release."""
from v228_protect import v, out, root, doc, rows, stamp
from pathlib import Path
import json,hashlib,os,sys,shutil
from deep_pm.catalogue_v226 import sha
census=v/'census'
receipts={f.name for f in v.glob('protect*.copy') if sum(1 for _ in open(f))==len(rows)}
assert receipts
p=v/sorted(receipts)[-1]
src=json.loads((v/'source.json').read_text())
with open(p) as fp:
 for i,(rel,digest,size) in enumerate(rows):
  fields=json.loads(next(fp))
  assert fields[:3]==[rel,digest,size]
  assert tuple(fields[3])==stamp((root/rel).stat())
  assert tuple(fields[4])==stamp((out/rel).stat())
  assert tuple(fields[3][:2])!=tuple(fields[4][:2])
  assert tuple(fields[3][:2])==tuple(src['objects'][i+1])
dest=out.parent/'recovery-8e67c0a'/'tests'
dest.mkdir(exist_ok=True,mode=0o700)
assert dest.resolve()==dest and not dest.stat().st_mode&0o077
items=[(v/'ngc5466_delta.parquet','ngc.parquet'),(census/'private_cold.json','private_cold.json'),(p,'verified.jsonl'),(Path('v228_cold.py'),'cold.py')]
for f,name in items:
 d=dest/name
 if not d.exists():
  with d.open('xb') as o,f.open('rb') as src:shutil.copyfileobj(src,o)
 assert sha(d)==sha(f)
print('validated',len(rows),sum(r[2] for r in rows),sha(p))
