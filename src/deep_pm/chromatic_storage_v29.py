"""After scan closure, remove only byte-verified duplicate range copies."""
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from .io import read_summary,digest,save_json


def verified(entry):
    folder,registered=entry
    ledger=folder/'chunks.json'
    if ledger.is_symlink() or folder.resolve()!=folder.absolute():
        raise ValueError('Unexpected range location')
    note=read_summary(ledger)
    src=Path(registered['source'])/'detections.csv'
    combined=folder.parent.parent/'search'/(folder.name+'.parquet')
    rec=read_summary(combined.with_suffix('.json'))
    if digest(combined)!=rec['sha'] or digest(ledger)!=rec['fragment_ledger']:
        raise ValueError('Changed evidence')
    if digest(src)!=note['source']:
        raise ValueError('Changed source')
    result=[]
    for i,item in enumerate(note['chunks']):
        p=folder/'csv'/('%05d.csv'%i)
        if p.name!=item['file'] or p.resolve()!=p.absolute() or p.stat().st_nlink!=1 or digest(p)!=item['sha']:
            raise ValueError('Different physical duplicate')
        s=p.stat()
        result.append(dict(rel=str(p.relative_to(folder.parent)),allocated=s.st_blocks*512,
                           size=s.st_size,inode=s.st_ino,mtime=s.st_mtime_ns,sha=item['sha'],
                           original=note['source'],merged=rec['sha']))
    return result


def run(b):
    v=b/'v2.9'
    base=v/'controls/v2.8'
    dest=v/'storage.json'
    evidence=base/'motion-evidence/evidence_summary.json'
    assert read_summary(evidence)['origins']==18110
    folder=base/'dense-tail'
    plan=v/'private_duplicate_removal.json'
    if dest.exists():
        assert digest(plan)==read_summary(dest)['ledger']
        return
    if not plan.exists():
        reg=read_summary(b/'v2.4/joint/registration/private_full_coordinate_plan.json')['cores']
        tasks=[(folder/e['core'],e) for e in reg if (folder/e['core']/'chunks.json').is_file()]
        with ThreadPoolExecutor(max_workers=5) as pool:
            result=[row for block in pool.map(verified,tasks) for row in block]
        save_json(plan,dict(duplicates=result,closure=digest(evidence)))
    snapshot=read_summary(plan)
    assert digest(evidence)==snapshot['closure']
    rows=snapshot['duplicates']
    for item in rows:
        p=folder/item['rel']
        if not p.exists():
            continue
        if p.resolve()!=p.absolute() or p.parent.parent.parent!=folder or p.parent.name!='csv':
            raise ValueError('Unsafe range')
        s=p.stat()
        if (s.st_ino,s.st_size,s.st_mtime_ns,s.st_nlink)!=(item['inode'],item['size'],item['mtime'],1):
            raise ValueError('Changed range')
        p.unlink()
    assert not any((folder/t['rel']).exists() for t in rows)
    save_json(dest,dict(ledger=digest(plan),closure=digest(evidence),files=len(rows),
        allocated_bytes=sum(r['allocated'] for r in rows),logical_bytes=sum(r['size'] for r in rows),
        scope='Only copied v2.9 dense-tail CSV ranges after signed original, fragments, merged searches and all-origin control evidence. All evidence, inputs and older products retained.'))


if __name__=='__main__':
    assert os.environ.get('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
