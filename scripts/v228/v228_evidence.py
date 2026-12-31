"""Private recovery kit. Retain verified inputs to scores; do not duplicate signed payloads."""
from pathlib import Path
import sys,os,json,hashlib,shutil,stat
from deep_pm.catalogue_v226 import sha
from v228_clean import archive,v
from itertools import chain
assert __debug__ and os.environ.get('SLURM_JOB_ID')
target=archive/'recovery-8e67c0a'/'v228'
target.mkdir(mode=0o700,exist_ok=True)
assert target.resolve()==target and target.stat().st_uid==os.getuid() and not target.stat().st_mode&0o077
files={}
if len(sys.argv)>1 and sys.argv[1]=='verify':
    f=target/'manifest.json'
    doc=json.loads(f.read_bytes())
    for rel,(n,s) in doc.items():
        p=target/rel
        assert p.resolve()==p and target in p.parents and p.stat().st_size==n and sha(p)==s
    print('independently verified',len(doc),sha(f))
    assert doc['cold_after.json']==doc['cold.json']
    report=dict(files=len(doc),bytes=sum(x[0] for x in doc.values()),sha256=sha(f))
    if (v/'evidence.json').exists():
        assert json.loads((v/'evidence.json').read_bytes())==report
    else:
        with (v/'evidence.json').open('x') as o:json.dump(report,o)
    sys.exit()
paths=[]
for area in ['run','gaia','census','area','disk','stellar','cleanup','replay2','inventory_home','inventory_scratch','inventory_archive']:
    paths.extend((v/area).rglob('*'))
paths.extend([p for p in v.iterdir() if p.is_file() and p.suffix in
              ['.json','.jsonl','.copy','.parquet','.step','.source','.nul'] and p.name not in
              ['private_audit.jsonl','gps1_inputs.json','bills.jsonl','evidence.json']])
for p in sorted(paths):
    if p.is_dir():continue
    assert stat.S_ISREG(p.lstat().st_mode) and p==p.resolve() and p.stat().st_uid==os.getuid()
    rel=p.relative_to(v)
    files[str(rel)]=[p.stat().st_size,sha(p)]
assert sum(x[0] for x in files.values())<30*2**30 and len(files)<4800
for rel,(n,s) in files.items():
    p=v/rel
    t=target/rel
    t.parent.mkdir(mode=0o700,parents=True,exist_ok=True)
    assert t.resolve()==t and target in t.parents
    if not t.exists():
        tmp=t.with_name(t.name+'.build')
        with tmp.open('xb') as out,p.open('rb') as src:
            shutil.copyfileobj(src,out,4<<20);out.flush();os.fsync(out.fileno())
        assert sha(tmp)==s
        os.link(tmp,t)
        if os.path.samefile(tmp,t):tmp.unlink()
    assert t.stat().st_size==n and sha(t)==s and sha(p)==s
with (target/'manifest.json').open('x') as o:json.dump(files,o,sort_keys=True)
print('independent archive',len(files),sum(x[0] for x in files.values()))
