"""Complete the NGC control ledger: the v2.20 role lock retains CMD rows only here.
Read signed v2.16 DR3 tests and original fit_ids of same-field static objects,
never change membership, P1 support, coefficients, predictions or J.
"""
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
import os
from pathlib import Path

import numpy as np
import pandas as pd

from . import cluster_v224 as c
from .catalogue_v223 import Catalogue
from .io import digest, read_summary, save_json
from .physics_v224 import write_private, reference


def stellar(b,origins):
    logs={}
    for name in ['v2.16/new','v2.15/expanded','v2.15','v2.13','v2.14']:
        p=b/name/'private_join.parquet'
        if not p.is_file():continue
        g,rec=read_stellar(b,origins,p)
        logs[name]=rec['n']
        if rec['n']:
            return g,dict(rec,source=name,prior=logs)
    return g,dict(n=0,prior=logs)


def read_stellar(b,origins,p):
    from .stellar_replay_v219 import COLS
    from .stellar_phot_v213 import sky
    from astropy.utils import iers
    from .astrometry import project
    iers.conf.auto_download=False
    sha=digest(p)
    if p==b/'v2.16/new/private_join.parquet':assert sha=='52a188b11eafdb8c946f5bf7f25996e7aa562ddb9dc62b136cd07dda59cf03aa'
    g=pd.read_parquet(p,columns=COLS+['member','maxgaia'],
                        filters=[('origin','in',origins),('sample','=','test')],use_threads=False)
    g=g[g.member].copy()
    if not len(g):
        return g,dict(n=0)
    t=pd.read_parquet(p.with_name('private_truth.parquet'))
    h=g.join(t,on='gid',validate='m:1')
    assert h.PMRA.notna().all()
    ok=(h.DUPLICATED_SOURCE==0)&(h.NON_SINGLE_STAR==0)&(h.IPD_FRAC_MULTI_PEAK<=2)&(
        h.RUWE<1.4)&(h.VISIBILITY_PERIODS_USED>=9)&(h.PARALLAX.abs()<15)&(
        np.hypot(h.PMRA,h.PMDEC)<500)&(h.ASTROMETRIC_EXCESS_NOISE_SIG<5)
    assert ok.all() and g.maxgaia.max()<=25.
    checks=[]
    for k,q in h.groupby('component'):
        a,ra,dec=sky(q)
        frame=reference(b,int(k))[0]
        here=project(ra,dec,frame)
        checks.append([abs(here-q[['dxe','dxn']].to_numpy()).max(),
                       abs(a.reshape(-1,10)-q[c.U].to_numpy()).max()])
    assert np.max(checks)<1.e-4
    assert g.groupby('gid').physical_id.nunique().max()==1
    return g.assign(role='test'),dict(n=g.sid.nunique(),join_sha=sha,checks=np.max(checks,axis=0),
                                      truth=digest(p.with_name('private_truth.parquet')))


def extract(pair):
    """One verified stream per origin. Never call visits() on large panels."""
    from .chromatic_visits_v29 import native
    from .production_targets_v27 import physical_groups
    from .unified_selection_v27 import observing_night
    from .color_design_v26 import observing_geometry
    from .astrometry import project
    from .unified_fit_v212 import apply
    from .stellar_solve_v216 import setup_targets
    e,t=pair
    src=Path(e['source'])
    ids=t[['physical_id','fit_ids','groups']].explode(['fit_ids','groups']).rename(columns={'fit_ids':'detection_id'})
    assert ids.detection_id.is_unique
    f=native(src,e,set(ids.detection_id),indexed=True)
    assert len(f)==len(ids)
    f=ids.merge(f,on='detection_id',validate='1:1')
    f.detector_id=f.detector_id.astype(str).str.replace(r'\.0$','',regex=True)
    groups=physical_groups(f,{})[0]
    assert np.array_equal(groups,f.groups) and f.time_scale.eq('TT').all()
    f['group']=groups
    f['night']=observing_night(f)
    src=t.set_index('physical_id')
    for col in ('origin','component','r','obs_gi','pointlike','magnitude_error_median','sid','role'):
        f[col]=f.physical_id.map(src[col])
    f['chrom']=f.physical_id.map(src.colour_support)
    f['magok']=f.physical_id.map(src.mag_support)
    f['je']=f.physical_id.map(src.pm_e)
    f['jn']=f.physical_id.map(src.pm_n)
    # Published colour and eligibility sufficient for the J point value, H and
    # common response. Do not propagate a new photometric error; E0 is retained.
    f['p22']=np.nan
    f['dxe']=f['dxn']=0.
    f[c.U]=0.
    v=[]
    for k,z in f.groupby('component'):
        m=M[int(k)]
        z=z.copy()
        z['gi0']=pd.Index(m[1]).get_indexer(z.group)
        assert z.gi0.min()>=0
        z[['cx','cy']]=project(z.ra_deg,z.dec_deg,m[0])-m[2][z.gi0.to_numpy()]
        kind,zen,am,_=observing_geometry(z,m[0])
        from .coordinate_metric import forward_jacobian
        jac=forward_jacobian(z.ra_deg,z.dec_deg,m[0])
        z['kind']=kind
        z[['ze','zn']]=np.linalg.solve(jac,zen[...,None])[...,0]
        z['sec_z']=am
        setup_targets(z)
        z[['jx','jy']]=apply(z,m,MODEL)[0]
        v.append(z)
    return pd.concat(v,ignore_index=True)


def stationary(b,d,origins,donors):
    with Catalogue(b/'v2.23/release.json') as cat:
        db=cat.db
        db.register('cores',pd.DataFrame({'origin':origins}))
        db.register('donors',pd.DataFrame({'physical_id':donors}))
        db.read_parquet(str(d/'private_index.parquet')).create_view('idx')
        t=db.sql("""select *, if(spec,'QSO','held') as role from idx
             where primary_sample and status='finite' and key_id>=0 and r>=21 and r<23 and
             ((origin in (select origin from cores) and (spec or held))
              or physical_id in (select physical_id from donors)) order by physical_id""").df()
        assert t.physical_id.is_unique
        print('stationary ledger',len(t),t.origin.nunique(),flush=True)
        t=cat.details(t)
    t['sid']=np.arange(len(t))+10000000
    reg={r['core']:r for r in read_summary(b/'v2.4/joint/registration/private_full_coordinate_plan.json')['cores']}
    global M,MODEL
    M={int(k):reference(b,int(k)) for k in t.component.unique()}
    MODEL=read_summary(b/'v2.12/lock.json')['model']
    jobs=[(reg[n],f) for n,f in t.groupby('origin')]
    with ProcessPoolExecutor(min(4,max(1,int(os.environ['NCPU']))),mp_context=get_context('fork')) as pool:
        result=pd.concat(pool.map(extract,jobs),ignore_index=True)
    del M
    return result


def separate(cc,cv,cmd_ids,donors):
    """Drop the entire auxiliary source at a shared identity or a shared detection."""
    duplicate=cc.detection_id.duplicated(keep=False)
    shared=cc.detection_id.isin(cv.detection_id)
    direct=cc.physical_id.isin(cmd_ids)
    cross=cc.groupby('physical_id').role.transform('nunique').gt(1)
    conflicts=cc.loc[direct|shared|duplicate|cross,'physical_id'].unique()
    bad=cc.physical_id.isin(conflicts)
    result=dict(raw=cc.groupby('role').physical_id.nunique().to_dict(),
                cmd_id=cc.loc[direct,'physical_id'].nunique(),
                shared_visits=int(shared.sum()),duplicate_visits=int(duplicate.sum()),
                cross_id=cc.loc[cross,'physical_id'].nunique(),
                removed=cc[bad].groupby('role').physical_id.nunique().to_dict(),
                donor_conflicts=int(pd.Index(conflicts).isin(donors).sum()))
    cc=cc.loc[~bad].copy()
    assert not cc.physical_id.isin(cmd_ids).any()
    assert cc.detection_id.is_unique and not cc.detection_id.isin(cv.detection_id).any()
    assert cc.groupby('physical_id').role.nunique().max()==1
    return cc,result


def run(b,d):
    assert __debug__ and os.environ.get('SLURM_JOB_ID')
    raw=read_summary(d/'public/cluster.json')
    ticket=read_summary(d/'public/predict.json')
    assert digest(d/'private_cluster_predictions.parquet')==raw['freeze']==ticket['products']['cluster']['sha']
    for path,key in [('visits','visits'),('remove','remove')]:
        assert digest(d/f'private_cluster_{path}.parquet')==raw['replay'][key]
    cv=pd.read_parquet(d/'private_cluster_visits.parquet')
    cv=cv[cv.role.eq('cluster')].copy()
    rm=pd.read_parquet(d/'private_cluster_remove.parquet')
    ix,field=c.nearby(d)
    pred=pd.read_parquet(d/'private_cluster_predictions.parquet')
    g,syn=c.validate_parent(b,pred,ix)
    origins=sorted(cv.origin.unique())
    fold=int(g.fold.iloc[0])
    graph=d/f'private_edges_cluster_{fold}.parquet'
    assert digest(graph)==ticket['fit'][fold]['graph_cluster'][1]
    donors=pd.read_parquet(graph).control.unique()
    target=d/'private_cluster_static.parquet'
    archive=d/'private_cluster_static.json'
    if archive.exists():
        rec=read_summary(archive)
        assert digest(target)==rec['sha']
        stat=pd.read_parquet(target)
    else:
        stat=stationary(b,d,origins,donors)
        # Keep only numerical J inputs necessary for direct replay.
        cols='physical_id sid role detection_id group origin component observation_time night kind r obs_gi pointlike magnitude_error_median chrom magok p22 je jn ra_deg dec_deg gi0 cx cy ze zn sec_z jx jy sigma_east_mas sigma_north_mas dxe dxn'.split()
        stat=stat[cols+c.U]
        write_private(stat,target)
        save_json(archive,dict(sha=digest(target),pred=raw['freeze']))
    ga,receipt=stellar(b,origins)
    print('test stars',receipt,flush=True)
    cmd_ids=pd.read_parquet(b/'v2.16/new/private_cluster.parquet',columns=['physical_id']).physical_id
    assert g.physical_id.isin(cmd_ids).all()
    cc,excluded=separate(pd.concat([stat,ga],ignore_index=True),cv,cmd_ids,donors)
    print('CMD and common detection exclusions',excluded,flush=True)
    assert not excluded['donor_conflicts']
    cc['sid']=pd.factorize(cc.physical_id)[0]+cv.sid.max()+1
    groups=sorted(cv[cv.early].group.unique())+sorted(cv[~cv.early].group.unique())
    # Stationary and Gaia controls only: no member deletion or injection repeated.
    vs=[]
    for k,z in cc.groupby('component'):
        v,_,_=c.replay(z,reference(b,int(k)),read_summary(b/'v2.12/lock.json')['model'])
        vs.append(v)
    vv=pd.concat(vs,ignore_index=True)
    nu=vv.role.ne('test')
    delta=abs(vv.loc[nu,['de','dn']].to_numpy()-vv.loc[nu,['je','jn']].to_numpy()).max()
    print('static J parity',delta,flush=True)
    assert delta<1e-5
    write_private(vv,d/'private_control_visits.parquet')
    v=c.offsets(pd.concat([cv,vv],ignore_index=True))
    t=field[field.rad.le(3.)].copy()
    t['cmd_conflict']=t.physical_id.isin(cmd_ids)
    t.loc[t.spec,'held']=False
    field=c.read_controls(b,g,t,v)
    field,scope=c.fields(g,field)
    assert all(a['matches_223'] for k in ('confirmed','spec','held') for a in scope[k].values())
    counts={}
    for flag,sel in [('full',g),('ring',g[g.on]),('off',g[~g.on])]:
        z=cv[cv.physical_id.isin(sel.physical_id)]
        counts[flag]=dict(scans=z[z.early].group.str.rsplit(':',n=1).str[0].nunique(),
                          run_cam=z[z.early].group.nunique(),exp=z[~z.early].group.nunique(),
                          nights=z[~z.early].night.nunique(),first_run=sel.early.nunique(),
                          last_night=sel.late.nunique(),n=len(sel),visits=len(z))
    local={}
    for name,q in [('all',g),('multi',g[g.primary_sample]),('recommended',g[g.high_quality])]:
        for method,t in [('matched1',q[q.on]),('off',q[~q.on]),('background',q)]:
            for k,a in [('bright',~t.faint),('faint',t.faint),('diff',t.on|~t.on)]:
                local[name,method,k]=int(t.loc[a,'local'].sum())
    out=dict(ledger=counts,exclusions=excluded,source=digest(Path(__file__)),base=digest(d/'public/cluster.json'),
             optical=receipt,parity=delta,rows=vv.groupby('role').sid.nunique().to_dict(),
             visits=digest(d/'private_control_visits.parquet'),nvisits=len(vv),
             local={'/'.join(k):val for k,val in local.items()},groups=c.group_stats(g,v,rm,groups),
             fields=scope,prediction=c.budget(v,g,groups),spatial=c.spatial(g,v,field,groups),
             control_pm=c.control_projection(v),donors=c.donor_audit(g,syn,d,ticket,v))
    save_json(d/'public/cluster_controls.json',c.clean(out))
    print('P2 static checks',counts,flush=True)


if __name__=='__main__':
    os.umask(0o077)
    root=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    run(root,root/'v2.24')

