"""Export only small, non-identifying verification receipts for Mac cross-checks."""
import os
from pathlib import Path
import json
import hashlib
os.umask(0o077)
from deep_pm import accept_guard_v223 as guard
from deep_pm import accept_storage_v223 as s

def filtered(proof):
    keep={'graph','paths','tested_missing','verifier'}
    view={k:proof[k] for k in keep if k in proof}
    for key in ('before','positive','negative'):
        view[key]={k:v for k,v in proof[key].items() if k in {
            'result','rc','sha','access','method','read_count','read_signature','manifest'}}
    assert view['positive']['result']==view['before']['result'] and view['negative']['rc']!=0
    return dict(guard=guard.GUARD,code=s.CODE,proof=view,sha=guard.seal(view))

if __name__=='__main__':
    root=Path(os.environ['PSCRATCH'])/'deep-proper-motion/v2.23'
    entry=s.record(root/'private_storage/B.json')
    public=filtered(entry['evidence'])
    assert s.sha(root/'receipts/cold.json')==public['proof']['positive']['result']
    target=root/'receipts/B-public.json'
    if not target.exists():s.write(target,public)
    assert s.read(s.protected_file(target))==public
    print('BRIDGE',s.sha(target))
