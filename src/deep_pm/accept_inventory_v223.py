"""Private per-path inventory. No removal, no link traversal, no catalogue mutation."""
import gzip,json,os,stat,time,threading,hashlib
from collections import defaultdict
from pathlib import Path
from queue import Queue
def category(name,link):
    if link:return 'resolve'
    if name.startswith(('v2.23/','v2.12/','v2.22/','v2.21/','v2.7/main-production/','v2.10/scope/','v2.9/adopted/','v2.4/joint/')):return 'protected'
    if name.endswith(('.py','.sh','.md','.txt','.json','.npz','.jsonl','.yaml','.tex','.fits','.fits.gz','.lock','.sqlite','.duckdb','.wal')):return 'source_or_evidence'
    if name.endswith(('.pyc','.partial','.tmp','.temp')) or 'spill' in name:return 'candidate_only'
    return 'unknown'
def inventory(root,out,threads):
    assert root==root.resolve() and root.is_dir() and root.stat().st_uid==os.getuid()
    dev=root.stat().st_dev
    start=time.monotonic()
    jobs=Queue();jobs.put(root)
    counts=defaultdict(lambda:[0,0,0,0]);errors=[];seen=set()
    lock=threading.Lock()
    def worker(i):
        with gzip.open(out/f'paths{i:02}.jsonl.gz','wt',compresslevel=1) as writer:
            while True:
                path=jobs.get()
                try:
                    if path is None:return
                    with os.scandir(path) as stream:
                        for e in stream:
                            try:
                                s=e.stat(follow_symlinks=False)
                                folder=stat.S_ISDIR(s.st_mode);link=stat.S_ISLNK(s.st_mode)
                                rel=e.path[len(str(root))+1:]
                                if folder and s.st_dev==dev and s.st_uid==os.getuid() and e.name!='.git':
                                    jobs.put(e.path)
                                obj=s.st_dev,s.st_ino
                                linkname=os.readlink(e.path) if link else None
                                reason=category(rel,link)
                                row=[rel,s.st_mode,s.st_uid,s.st_dev,s.st_ino,s.st_nlink,s.st_size,s.st_blocks*512,s.st_mtime_ns,s.st_ctime_ns,linkname,os.path.realpath(e.path) if link else None,reason]
                                writer.write(json.dumps(row,ensure_ascii=True,separators=(',',':'))+'\n')
                                key='/'.join(rel.split('/')[:2]) if '/' in rel else rel
                                with lock:
                                    t=counts[key]
                                    t[3]+=1
                                    if not folder and s.st_nlink>1:
                                        if obj in seen:continue
                                        seen.add(obj)
                                    t[0]+=s.st_blocks*512
                                    t[1]+=s.st_size
                                    t[2]+=1
                            except OSError as exc:errors.append(str(exc))
                except OSError as exc:errors.append(str(exc))
                finally:jobs.task_done()
    workers=[threading.Thread(target=worker,args=(i,),daemon=True) for i in range(threads)]
    for w in workers:w.start()
    while jobs.unfinished_tasks:
        time.sleep(8 if threads>2 else .25)
        print(root.name,int(time.monotonic()-start),jobs.unfinished_tasks,sum(z[3] for z in list(counts.values())),flush=True)
    for w in workers:jobs.put(None)
    for w in workers:w.join()
    total=[sum(t[i] for t in counts.values()) for i in range(4)]
    meta=dict(root=str(root),seconds=time.monotonic()-start,errors=errors,totals=dict(counts),total=total,
              fields='relative mode uid dev ino nlink bytes allocated mtime_ns ctime_ns link target review'.split())
    (out/'inventory.json').write_text(json.dumps(meta))
    print(total,len(errors),sorted(counts.items(),key=lambda x:-x[1][0])[:16])
if __name__=='__main__':
    assert os.environ.get('SLURM_JOB_ID')
    base=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    for tag,root in [('scratch',base),('home',Path.home().resolve(strict=True)/'projects/deep-proper-motion')]:
        out=base/'v2.23'/('private_inventory_'+tag)
        if (out/'inventory.json').exists():continue
        if out.exists():
            assert out.resolve()==out and out.stat().st_uid==os.getuid() and not any(out.iterdir())
        else:out.mkdir()
        inventory(root,out,14 if tag=='scratch' else 3)
