"""Post-index identity and immutable input audit, independent from the quality analysis."""
from pathlib import Path
import os,time,json
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import duckdb
from .catalogue_v223 import AMEND,ORIG,J,RELEASE,verified,read_summary,digest,literal
from .accept_index_v223 import save
from .unified_release_v212 import open_master
from .unified_model_v212 import clean

def bindings(b):
    files={'v2.12/release.json':RELEASE}
    prod=b/J
    for name,h in read_summary(verified(b/'v2.12/release.json',RELEASE))['inputs'].items():
        files['v2.12/'+name]=h
    for key in ('v2.11','v2.10','v2.9',AMEND):
        files[key+'/release.json']=digest(b/key/'release.json')
    r=read_summary(b/'v2.9/release.json')
    files[AMEND+'/amendments.duckdb']=r['amendment_database']
    files['v2.9/private_trial_support.parquet']=r['trial_support']
    files['v2.11/private_applicability.parquet']=read_summary(b/'v2.11/release.json')['support']
    files['v2.10/private_applicability.parquet']=read_summary(b/'v2.10/release.json')['statuses']
    files['v2.10/scope/scope.json']=read_summary(b/'v2.10/release.json')['scope']
    files['v2.7/main-production/master_catalogue.json']=read_summary(b/AMEND/'release.json')['parent_manifest']
    files['v2.4/joint/registration/private_full_coordinate_plan.json']=digest(b/'v2.4/joint/registration/private_full_coordinate_plan.json')
    for k in ['v2.11','v2.10','v2.9']:
        files[k+'/decision.json']=digest(b/k/'decision.json')
    for nm,sha in read_summary(b/'v2.11/release.json')['dependencies'].items():
        if (b/'v2.11'/(nm+'.json')).exists():files['v2.11/'+nm+'.json']=sha
    for name in ['receipts/index.json','receipts/probes.json','keymap.json']:
        files['v2.23/'+name]=digest(b/'v2.23'/name)
    rows=read_summary(b/'v2.23/receipts/index.json')['parts']
    assert len(rows)==33
    for i,part in enumerate(rows):
        files['v2.23/index/%02d.parquet'%i]=part['sha']
        assert part['signature'][:2]==[RELEASE,read_summary(b/'v2.10/scope/scope.json')['parts'][f'{i}.parquet']]
        files['v2.10/scope/%d.parquet'%i]=part['signature'][1]
    assert np.array([t['n'] for t in rows]).sum(0)[[0,3,4,5,6,8]].tolist()==[902921192,0,518647598,270734256,262680024,258785]
    result=[]
    for i,x in enumerate(read_summary(prod/'reference.json')['components']):
        k=J+'/reference/component-%04d/adopted.npz'%i
        files[k]=x['sha']
        with np.load(verified(b/k,x['sha']),allow_pickle=False) as a:
            assert a['position'].shape==(x['groups'],2) and a['draws'].shape==(x['groups'],48,2)
            assert np.isfinite(a['position']).all() and np.isfinite(a['draws']).all()
            result.append([i,x['groups'],x['nsc']])
    assert len(result)==4
    files.update({J+'/delta/'+name:h for name,h in read_summary(prod/'private_state_manifest.json')['files'].items()})
    def origin(v):
        name=ORIG+'/'+v['core']+'.parquet'
        return name,read_summary((b/name).with_suffix('.json'))[Path(name).name]
    plan=read_summary(b/'v2.4/joint/registration/private_full_coordinate_plan.json')
    with ThreadPoolExecutor(10) as pool:files.update(pool.map(origin,plan['cores']))
    files['v2.7/main-production/closure/master.duckdb']=digest(b/'v2.7/main-production/closure/master.duckdb')
    return files,result

def state(b,files,deep=False):
    def inspect(pair):
        name,sha=pair
        p=b/name
        q=p.stat()
        if deep:verified(p,sha)
        return name,[q.st_dev,q.st_ino,q.st_size,q.st_mtime_ns,q.st_ctime_ns]
    with ThreadPoolExecutor(min(16,int(os.getenv('NCPU',8)))) as pool:return dict(pool.map(inspect,files.items()))

def audit(b):
    d=b/'v2.23'
    path=d/'private_dependencies.json'
    if not path.exists():
        files,ref=bindings(b)
        meta=state(b,files)
        save(path,dict(files=files,ref=ref,stat=meta))
    else:
        t=read_summary(path)
        assert t['stat']==state(b,t['files'])
    print('bound inputs',flush=True)
    with open_master(b) as db:
        db.execute("set threads=24;set memory_limit='53GB';set max_temp_directory_size='90GiB';set preserve_insertion_order=false")
        db.execute('set temp_directory=?',[os.environ['TMPDIR']])
        # DESCRIBE binds only the schema. Do not fetch or display the full relation.
        cols=[x[0] for x in db.execute('describe master').fetchall()]
        assert set('ids key_id scan_zone reference_component pmra pmdec cov4'.split())<=set(cols)
        save(d/'private_sql.json',dict(schema=cols,views=db.execute("select database_name,view_name,sql from duckdb_views() where not internal").fetchall()))
        print('schema',len(cols),flush=True)
        db.read_parquet(str(d/'index/*.parquet')).create_view('idx')
        aliases=db.execute("select count(*),count(distinct previous_id),count(distinct adopted_id) from changed.aliases").fetchone()
        assert aliases[0]==aliases[1] and aliases[2]<=258785
        assert not db.execute('select count(*) from changed.aliases anti join changed.additions on adopted_id=physical_id').fetchone()[0]
        orphan=db.execute('select count(*) from idx semi join changed.aliases on previous_id=physical_id').fetchone()[0]
        assert orphan==0,orphan
        print('aliases',aliases,flush=True)
        err=db.sql('''select count(*) from (select key_id,physical_id from idx where key_id<0
            except select key_id,physical_id from changed.additions)''').fetchone()[0]
        assert err==0
        # Exact distinct counts, deterministic disjoint hash partitions (no hash equality shortcut).
        counts=[]
        for i in range(6):
            marker=d/f'private_identity_{i}.json'
            if not marker.exists():
                partial=[]
                for col in ['key_id','physical_id']:
                    n,u=db.execute(f"select count(*),count(distinct {col}) from idx where hash({col})%6={i}").fetchone()
                    assert n==u
                    partial.append(n)
                save(marker,[digest(path),partial])
            h,part=read_summary(marker);assert h==digest(path)
            counts.append(part);print('exact',i,part,flush=True)
        assert np.array(counts).sum(0).tolist()==[902921192]*2
        save(d/'receipts/identity.json',dict(binding=digest(path),references=read_summary(path)['ref'],
             alias=aliases,superseded_present=orphan,exact=counts,fields=len(cols)))
if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    audit(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
