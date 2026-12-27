"""Read-only tie-breaks for inventory lookalikes and alias blockers (Slurm)."""
from pathlib import Path
import os, sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from . import accept_storage_v223 as g
from .pending_v223 import ATTEMPT

def main(tag):
    assert tag.isdigit() and os.environ['SLURM_JOB_ID'].isdigit()
    b=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    d=b/'v2.23/private_storage'
    c=g.record(d/f'census-{tag}.json')
    evidence={}
    for name in ['scratch','home']:
        top=Path(c[name]['root'])
        for part in c[name]['parts']:
            for rel,dest in part['aliases']:
                path=top/rel
                now=path.resolve() if path.is_symlink() else None
                for target in [Path(dest),now]:
                    if target and (target==b/ATTEMPT or target in (b/ATTEMPT).parents or b/ATTEMPT in target.parents):
                        evidence[str(path)]=[dest,str(now),os.readlink(path) if now else None]
    print('ALIAS',len(evidence),list(evidence.items())[:3],flush=True)
    rows=g.record(d/f'survey-{tag}.json')['same_name_size']
    def hash_one(pair):
        size,leaf,paths=pair
        results=[]
        for loc,name,_ in paths:
            p=Path(c[loc]['root'])/name
            if not p.is_file() or p.resolve()!=p or p.stat().st_uid!=os.getuid() or p.stat().st_nlink!=1:
                results.append([loc,name,None])
                continue
            old=g.describe(p)
            digest=g.sha(p)
            results.append([loc,name,digest if g.describe(p)==old and old[3]==size else None])
        return [size,leaf,results]
    with ThreadPoolExecutor(max_workers=min(8,int(os.environ['NCPU']))) as ex:
        out=list(ex.map(hash_one,rows))
    z=Counter()
    for size,leaf,paths in out:
        sig=[q[-1] for q in paths]
        kind='changed' if None in sig else ('equal' if len(set(sig))==1 else 'distinct' if len(set(sig))==len(sig) else 'mixed')
        z[kind]+=1
        if kind!='distinct':print(kind,size,leaf,[p[1] for p in paths][:2],flush=True)
    g.sealed(d/('retention-'+os.environ['SLURM_JOB_ID']+'.json'),dict(inventory=tag,review=evidence,groups=out))
    print('DIAGNOSTIC',dict(z),flush=True)

if __name__=='__main__':main(sys.argv[1])
