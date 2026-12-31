"""Summarize approved private receipts. Never exports filenames, job numbers or raw commands."""
import hashlib,json,csv,sys
from datetime import datetime,timezone
from pathlib import Path
from v228_volumes import category
base=Path(sys.argv[1])
out=base/'results/summary/v228'
def read(path):
    return json.loads(path.read_bytes())
def private(folder,item):
    p=base/folder/item
    sig=hashlib.sha256(p.read_bytes()).hexdigest()
    assert sig==p.with_suffix('.sha256').read_text().strip()
    return read(p)
a=private('mac-journal','after')
b=private('mac-pass2','after')
assert a['verified']==146 and b['totals']['proof'][:2]==[a['verified'],a['logical']]
assert b['totals']['stale'][0]==9
rec={'first':a,'second':b,'first_gates':private('mac-journal','before')['gate'],'second_gates':private('mac-pass2','before')['tests']}
for k in ['first','second']:
    obj=rec[k]
    obj['delta_free']=obj['after'][0]-obj['before'][0]
(out/'disk/mac.json').write_text(json.dumps(rec,sort_keys=True,indent=2)+'\n')
with (out/'disk/versions.csv').open('w') as f:
    w=csv.writer(f)
    w.writerow('snapshot,location,version,allocated_B,logical_B,items,files,mtime_max_utc,atime_max_utc,visits_B,purpose,evidence,recovery'.split(','))
    for snapshot,pattern in [('initial','mac-first/mac*.json'),('close','mac-final/mac*.json'),('inventory','results/summary/v228/disk/nersc_*.json')]:
        for p in sorted(base.glob(pattern)):
            mac=p.name.startswith('mac_')
            for ver,info in sorted(read(p).items()):
                fmt=lambda n:datetime.fromtimestamp(n/1e9,timezone.utc).isoformat() if n else ''
                used=fmt(info[5]) if mac else ''
                if mac:
                    why='git or private stage, individual eligibility only';cost='originals retained'
                elif ver=='v2.27':
                    why='release, split, wideaudit, visit replay';cost='verified CFS reader; raw replay not replaceable by CFS reader'
                elif ver in ['v2.12','v2.23','v2.26']:
                    why='pinned release, parent or roles';cost='unique evidence, full refit prohibited'
                elif ver in ['v2.2','v2.3','v2.4','v2.24','v2.25','other']:
                    why='runtime or mixed dependencies';cost='not proven reproducible, preserve except sealed subset'
                else:
                    why='inventory and version records';cost='no verified full substitute, retain'
                w.writerow([snapshot,p.stem,ver,*info[:4],fmt(info[4]),used,'' if mac else info[5],category(ver),why,cost])
