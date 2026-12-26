"""Read-only non-following inventory. Emit metadata into new private workspace only."""
import os,time,json,heapq,stat,hashlib,threading
from queue import Queue
from pathlib import Path
from collections import defaultdict
B=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
O=B/'v2.16'
def run():
    assert os.getenv('SLURM_JOB_ID')
    from .stellar_cluster_v216 import preflight
    try:
        p=preflight(B)
        (O/'private_preflight.json').write_text(json.dumps(p))
        print('cluster',p,flush=True)
    except Exception as e:print('metadata',repr(e),flush=True)
    q=Queue()
    totals=defaultdict(lambda:[0]*8)
    large=[];top=[];locks=[];seen=set();bad=[]
    lock=threading.Lock()
    def push(p):
        q.put(str(p))
    def worker():
        while True:
            folder=q.get()
            try:
                with os.scandir(folder) as listing:
                    for item in listing:
                        try:
                            s=item.stat(follow_symlinks=False)
                            d=item.path
                            isdir=stat.S_ISDIR(s.st_mode)
                            if isdir:push(d)
                            link=stat.S_ISLNK(s.st_mode)
                            if not isdir and s.st_nlink>1:
                                k=(s.st_dev,s.st_ino)
                                with lock:
                                    if k in seen:continue
                                    seen.add(k)
                            parts=d[len(str(B))+1:].split('/') if d.startswith(str(B)+'/') else []
                            key=str(B.joinpath(*parts[:min(2,len(parts))])) if parts else ('HOME' if not d.startswith(str(B.parent)) else 'external')
                            if len(parts)>1 and not isdir and len(parts)==2:key=str(B/parts[0])+' [files]'
                            if len(parts)==1 and not isdir:key=str(B)+' [files]'
                            if link or isdir or s.st_uid!=os.getuid():typ='other'
                            elif d.endswith(('.wal','.lock','.partial','.part','.tmp')) or 'spill' in d:typ='inspect'
                            else:typ='regular'
                            entry=(s.st_blocks*512,d,s.st_size,s.st_dev,s.st_ino,s.st_nlink,s.st_mtime)
                            with lock:
                                r=totals[key]
                                r[0]+=s.st_blocks*512;r[1]+=s.st_size;r[2]+=int(not isdir);r[3]+=int(isdir)
                                r[4]+=int(link);r[5]+=int(typ=='inspect');r[6]=max(r[6],s.st_mtime);r[7]+=int(not isdir and s.st_nlink>1)
                                if typ=='inspect' and (d.endswith('.wal') or s.st_size>10000000 or d.endswith('.lock')):locks.append(entry)
                                if not isdir:
                                    if s.st_size>=2**30:large.append(entry)
                                    if len(top)<100:heapq.heappush(top,entry)
                                    elif entry>top[0]:heapq.heapreplace(top,entry)
                            if isdir:time.sleep(.0005)
                        except OSError:bad.append(item.path)
            except OSError:bad.append(folder)
            finally:q.task_done()
    for x in [B,Path.home()/'projects/deep-proper-motion',B.parent/'proper_motion']:
        if x.is_dir():push(x)
    for _ in range(18):threading.Thread(target=worker,daemon=True).start()
    st=time.monotonic()
    while True:
        time.sleep(10)
        done=not q.unfinished_tasks
        with lock:
            info=dict(totals=totals,large=large,top=sorted(top,reverse=True),inspect=locks,errors=bad,left=q.unfinished_tasks,complete=done,stamp=time.time())
            tmp=O/'private_storage.part'
            tmp.write_text(json.dumps(info))
            tmp.replace(O/'private_storage.json')
            print('progress',int(time.monotonic()-st),sum(r[0] for r in totals.values()),sum(r[2] for r in totals.values()),len(bad),q.unfinished_tasks,flush=True)
        if done:break
if __name__=='__main__':run()
