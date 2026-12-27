"""Suppress small cells before export from the private run."""
from pathlib import Path
import json,sys

if __name__=='__main__':
    path=Path(sys.argv[1])
    o=json.loads(path.read_text())
    for k,v in o['pm'].items():
        if v['n']<5:
            o['pm'][k]={'n':v['n']}
            continue
        for j,n in enumerate(v['held']):
            if 0<n<5:
                def mask(a):
                    if not isinstance(a[0],list):a[12+j]=None
                    else:
                        for row in a:mask(row)
                for col in ('estimate','factorial','ci','interaction'):
                    if col in v:mask(v[col])
    path.with_suffix('.public.json').write_text(json.dumps(o,allow_nan=False,separators=(',',':')))
