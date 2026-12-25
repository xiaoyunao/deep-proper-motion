"""Read-only manifest for bounded subtrees. No removal mode."""
import os,sys,json,hashlib,stat
from pathlib import Path
from collections import Counter
def inventory(root,local=False):
    paths={}
    if local:
        for p in root.iterdir():
            if p.name not in ['src','tests','scripts','.pytest_cache']:paths[p]='C'
        for n in ['src','tests','scripts']:
            for p in (root/n).glob('**/__pycache__'):paths[p]='A'
            for p in (root/n).iterdir():
                if p.name!='__pycache__':paths[p]='C'
        if (root/'.pytest_cache').exists():paths[root/'.pytest_cache']='A'
        other=root.with_name(root.name+'-stellar-v22')
        if other.exists():paths[other]='C'
    else:
        for v in (2,3,4,6,7):
            p=root/f'v2.{v}/tmp'
            if p.exists():paths[p]='B'
        for v in (8,9,10,11,12,13):
            for p in (root/f'v2.{v}').iterdir():
                if p.name.startswith(('release-','run-')):paths[p]='B'
                elif p.is_file() or p.name in ['comparison','native','visits','graphs','active','refined']:paths[p]='C'
        for n in ['v2.4/joint/registration','v2.7/main-production/origins','v2.12/production/owners','v2.12/production/delta','v2.12/production/motion_photometry','v2.7/reference-flags','v2.6/visits']:
            paths[root/n]='C'
        for k in ['v2.7/main-production/closure-attempt-63000228','v2.7/main-production/closure-detached','v2.7/main-production/native-area-detached-20','v2.8/adoption-pilot','v2.8/motion-evidence-pilot','v2.6/wide-owners-pilot']:
            paths[root/k]='B'
        for k in ['v2.7/main-production/graph','v2.7/main-production/reference','v2.9/adopted/v2.8/adoption/science','v2.12/production/reference']:
            paths[root/k]='C'
    out=[]
    for p,role in sorted(paths.items()):
        if not p.exists():continue
        record=Counter()
        h=hashlib.sha256()
        def count(x):
            s=x.lstat()
            if stat.S_ISLNK(s.st_mode):
                record['symlinks']+=1
                return
            if not stat.S_ISREG(s.st_mode):return
            if s.st_nlink!=1:
                record['linked']+=1
                return
            record['files']+=1
            record['allocated']+=s.st_blocks*512
            record['logical']+=s.st_size
            record['mtime']=max(s.st_mtime,record['mtime'])
            h.update(str((str(x),s.st_ino,s.st_size,s.st_mtime_ns)).encode())
        if p.is_file():count(p)
        elif not p.is_symlink():
            for base,dirs,files in os.walk(p):
                dirs[:]=sorted(d for d in dirs if Path(base)/d not in paths)
                for n in sorted(files):count(Path(base)/n)
        if record['files']:
            out.append(dict(path=str(p),tier=role,key=hashlib.sha256(str(p).encode()).hexdigest()[:12],verify=h.hexdigest(),**record))
    for r in out:
        rel=os.path.relpath(r['path'],root)
        r.update(version=rel.split('/')[0],last_use='mtime only; may still be read',
            backup='not verified; assume unique',active='check live dependencies and snapshots again before any action',
            reclaim_files_upper=r['files'] if r['tier']=='A' else 0,usage={'A':'regenerable interpreter cache','B':'historical intermediate or executable snapshot, archive or resolve dependencies first','C':'master provenance, source or validation evidence'}[r['tier']],
            rebuild={'A':'automatic upon local import','B':'unknown until archived and verified','C':'not budgeted, preserve'}[r['tier']],
            verified_free=0,estimated_upper=r['allocated'] if r['tier']=='A' else 0,
            verify_by='repeat read-only stat walk; compare fingerprint, linked files, terminal jobs and protected dependency ledger')
    return sorted(out,key=lambda x:-x['allocated'])
if __name__=='__main__':
    local='--mac' in sys.argv
    if local:
        root=Path.cwd()
        output=Path.home()/'.dpm214'
        output.mkdir(exist_ok=True,mode=0o700)
    else:
        assert os.getenv('SLURM_JOB_ID')
        root=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
        output=root/'v2.14'
        from .stellar_inventory_v213 import BASE,digest,read_summary
        r=root/'v2.12/release.json'
        assert digest(r)==BASE
        for k,v in read_summary(r)['inputs'].items():assert digest(r.parent/k)==v
        for n,k in [('private_join','model'),('private_refined','refined')]:
            assert digest(root/f'v2.13/{n}.parquet')==read_summary(root/f'v2.13/{k}.json')['data' if k=='model' else 'sha']
        print('signed inputs verified',flush=True)
    rows=inventory(root,local)
    for label,items in [('bytes',rows),('inodes',sorted(rows,key=lambda x:-x['files']))]:
        (output/f'private_{label}.json').write_text(json.dumps(items,indent=2))
    for k in 'ABC':
        sub=[r for r in rows if r['tier']==k]
        print(k,len(sub),sum(x['allocated'] for x in sub),sum(x['files'] for x in sub),[(x['path'],x['allocated']) for x in sub[:4]])

def annotate(output):
    """Supplement this run's read-only inventory without walking historical trees again."""
    for k in ['bytes','inodes']:
        p=output/('private_'+k+'.json')
        records=json.loads(p.read_text())
        for r in records:
            rel=Path(r['path']).relative_to(output.parent)
            r.update(version=rel.parts[0],last_use='mtime is only a lower bound; check read dependencies',
                usage=' / '.join(rel.parts[1:])+' · '+r['usage'],
                backup='not verified; treat as unique',
                active='protected pending explicit dependency and queue check',
                reclaim_files_upper=0)
        (output/('private_review_'+k+'.json')).write_text(json.dumps(records,indent=2))
