"""Frozen T influence replay and out-of-run/night positions. NERSC only."""
from pathlib import Path
import os,sys,hashlib

import numpy as np
import pandas as pd

from . import stellar_early_v216 as old, stellar_fit_v217 as frozen, stellar_field_v217 as grid
from .stellar_readout_v216 import primary
from .io import read_summary,save_json,digest

B=old.B
D=B/'v2.18'
ROOTS={'dev':old.O/'expanded','new':old.OUT,'fresh':frozen.D/'fresh','extra':D/'extra'}
LABELS=['test','held','HLC','GPS1+','QSO']


def blocks(H,j,weight,early,night):
    """Derivatives wrt marginal variances and off-diagonal NSC night covariance."""
    A=np.einsum('pni,nij->pnj',H,j)
    def gram(mask):
        return np.einsum('pni,n,qni->pq',A,mask/weight,A)
    late=~early
    s=A[:,late,:].transpose(1,0,2)
    ids,bins=np.unique(night[late],return_inverse=True)
    U=np.zeros((len(ids),2,2))
    np.add.at(U,bins.ravel(),s)
    def cov(v):
        return np.einsum('nip,njp->ij',v,v)
    return dict(Gsd=gram(early).ravel(),Gns=gram(late).ravel(),Goff=(cov(U)-cov(s)).ravel())


def predict(t,y,c,j,draw,photo,early,night,runs,key,sdss):
    """Select one group, then one position. Never randomize using the residual."""
    ids=runs if sdss else night
    mask=early if sdss else ~early
    choices=np.unique(ids[mask])
    if len(choices)<2:return None
    take=mask&(ids==choices[key%len(choices)])
    idx=np.flatnonzero(take)
    a=idx[(key//len(choices))%len(idx)]
    train=~take
    if train.sum()<2 or np.ptp(t[train])<.5:return None
    fit=old.fit_vector_motion(y[train],t[train],c[train],t[a])
    H=np.zeros((2,len(t),2))
    H[:,train]=-fit.influence[[0,2]]
    H[:,a]=np.eye(2)
    inv=np.linalg.inv(j[a])
    H=np.einsum('ij,jna->ina',inv,H)
    R=inv@(y[a]-fit.coeff[0])
    w=np.ones(len(t))
    w[train]=fit.weight
    W=np.einsum('pni,nij,qnj->pq',H,c/w[:,None,None],H)
    u=np.einsum('pni,ndi->dp',H,draw)
    W+=np.cov(u.T)
    v=np.einsum('pni,nij->pj',H,photo)
    W+=v@v.T
    return dict(Te=R[0],Tn=R[1],W=W.ravel(),dropped=len(idx),test_group=ids[a],
                **blocks(H,j,w,early,night))


def evaluate(g,k):
    old.setup_targets(g)
    m=old.prod.CTX[1][k]
    base,t,c,j,d,photo=old.apply(g,m,old.prod.CTX[2])
    gi=g.gi0.to_numpy(int)
    yj=old.ker.xy(g,'j')
    np.testing.assert_allclose(base-(m[2][gi]-old.prod.CTX[-1][k][2][gi]),yj,atol=1e-5,rtol=0)
    shift,draw=grid.lookup(g,k)
    y=yj-(j@shift[...,None])[...,0]
    noise=m[3][gi]+draw@j.transpose(0,2,1)
    prior=j@g[old.GP].to_numpy().reshape(-1,2,5)
    truth=g[['dxe','dxn']].to_numpy()
    ext=g[['other_e','other_n']].to_numpy()
    data={key:g[key].to_numpy() for key in frozen.DATA}
    gaia=g['sample'].eq('test').to_numpy()
    z=g.loc[gaia,['sid','origin','ra_deg','dec_deg','group','night','kind','pointlike','r','observation_time',
                 'sigma_east_mas','sigma_north_mas']].rename(columns=dict(sigma_east_mas='raw_e',sigma_north_mas='raw_n')).copy()
    back=np.linalg.inv(j[gaia])
    z[['x','y']]=(back@(y[gaia]-truth[gaia])[...,None])[...,0]
    z['common']=list(((noise[gaia]+d[gaia])@back.transpose(0,2,1)).reshape(len(z),96))
    z['gradient']=list((back@np.concatenate((photo[gaia],prior[gaia]),axis=2)).reshape(len(z),14))
    src=g.drop_duplicates('sid')
    out=src[['physical_id','sid','sample','origin','mode','zone','r','pointlike','error_e','error_n',
             'other_e','other_n','refmag','component']].reset_index(drop=True).copy()
    out['color']=src.obs_gi.to_numpy()
    runs=g.group.str.rsplit(':',n=1).str[0].to_numpy()
    absolute=src[['je','jn']].to_numpy(float)
    hashes=pd.util.hash_pandas_object(src.physical_id,index=False).to_numpy()
    idx=np.r_[src.index,len(g)]
    rows=[]
    tests=[]
    for b,(lo,hi) in enumerate(zip(idx,idx[1:])):
        s=slice(lo,hi)
        gg={key:v[s] for key,v in data.items()}
        lab=gg['sample'][0]
        sid=gg['sid'][0]
        early=gg['kind']=='APO/r'
        night=gg['night']
        late=~early
        assert late.any() and early.any()
        ref=truth[s] if gaia[lo] else None
        def solution(x,err):
            fit,pm,H=old.trial(t[s],x[s],c[s],m[0],ref)
            e=old.var.variance(gg,t[s],fit,H,j[s],err,d[s],photo[s],prior[s] if gaia[lo] else None,{})
            if lab in ('HLC','GPS1+'):pm=pm-ext[lo]
            return fit,pm,H,e['cov']
        fit,pm,H,W=solution(y,noise[s])
        nlate=len(set(night[late]))
        row=dict(sid=sid,task='pm',joint=True,strict=True,Te=pm[0],Tn=pm[1],W=W,
                 Tse=np.sqrt(W[0]),Tsn=np.sqrt(W[3]),Tvisits=hi-lo,span=np.ptp(t[s]),
                 nruns=len(set(runs[s][early])),nnights=nlate,repeat=nlate<late.sum(),
                 early=runs[s][early][0],late=night[late][-1],**blocks(H,j[s],fit.weight,early,night))
        if CONTROL is None:
            _,J,_,V=solution(yj,m[3][gi[s]])
            if lab not in ('test','held'):
                motion=J+ext[lo] if lab in ('HLC','GPS1+') else J
                row['jerr']=np.linalg.norm(motion-absolute[b])/max(1.,np.linalg.norm(motion))
            row.update(Je=J[0],Jn=J[1],Jse=np.sqrt(V[0]),Jsn=np.sqrt(V[3]))
        rows.append(row)
        for side in ('sdss','nsc'):
            h=predict(t[s],y[s],c[s],j[s],noise[s]+d[s],photo[s],early,night,runs[s],int(hashes[b]),side=='sdss')
            if h:tests.append(dict(sid=sid,task=side,**h))
    a=out.merge(pd.DataFrame(rows),on='sid',validate='1:1')
    if CONTROL is not None:
        q=CONTROL.loc[a.sid]
        assert np.array_equal(q.physical_id.to_numpy(),a.physical_id.to_numpy())
        a['dpm']=np.abs(a[['Te','Tn']].to_numpy()-q[['Te','Tn']].to_numpy()).max(1)
        a['dcov']=np.abs(np.stack(a.W)-np.stack(q.Tcov)).max(1)
        assert a.dpm.max()<1e-5 and a.dcov.max()<1e-5,(a.dpm.max(),a.dcov.max())
        for col in ('Je','Jn','Jse','Jsn','Te','Tn','Tse','Tsn','Tcov'):
            a['W' if col=='Tcov' else col]=q[col].to_numpy()
    else:
        a['dpm']=a['dcov']=0.
    if tests:
        keys=['sid','pointlike','sample','r','origin','early','late','nruns','nnights','repeat']
        p=pd.DataFrame(tests).merge(a[keys],on='sid',validate='m:1')
        a=pd.concat([a,p],ignore_index=True)
    return a,z

def part(name):
    receipt=TMP/(name+'.json')
    files=[TMP/(name+'_'+x+'.parquet') for x in ('pm','visits')]
    if not receipt.exists():
        tasks=[]
        for k,g in F.iloc[SETS[name]].groupby('component'):
            tasks.append(evaluate(g.sort_values(['sid','observation_time']).reset_index(drop=True),k))
        for path,items in zip(files,zip(*tasks)):
            frozen.write_table(pd.concat(items,ignore_index=True),path)
        save_json(receipt,dict(signature=SIGN,sha=list(map(digest,files))))
    else:
        assert read_summary(receipt)==dict(signature=SIGN,sha=list(map(digest,files)))


def prepare(stage,src,sign):
    global CONTROL
    # No row selection on the new or stored PM value.
    CONTROL=None
    cols=('physical_id detection_id sid sample origin mode zone r pointlike error_e error_n other_e '
          'other_n refmag component group night kind observation_time gid ra_deg dec_deg '
          'sigma_east_mas sigma_north_mas gi0 obs_gi sec_z ze zn chrom magok p22 magnitude_error_median '
          'cx cy jx jy dxe dxn je jn').split()+list(old.GP)
    f=pd.read_parquet(src,columns=cols,filters=[('sample','in',LABELS)],use_threads=False)
    assert f.detection_id.is_unique
    flow=dict(input=f.sid.nunique())
    if stage=='extra':
        f=f[frozen.unseen(f,(*frozen.HISTORY,frozen.D/'fresh'))].reset_index(drop=True)
        flow['novel']=f.sid.nunique()
        a=f.drop_duplicates('sid').set_index('sid').copy()
        t=f.groupby('sid').observation_time
        a['span']=(t.max()-t.min())/365.25
        sd=f.kind.eq('APO/r')
        a['joint']=sd.groupby(f.sid).any()&(~sd).groupby(f.sid).any()
    else:
        file=frozen.D/f'private_{stage}_fit.parquet'
        receipt=read_summary(frozen.D/f'{stage}_fit.json')
        assert receipt['inputs']['source']==sign['source'] and receipt['sha']==digest(file)
        sign['control']=receipt['sha']
        CONTROL=pd.read_parquet(file,use_threads=False).set_index('sid',verify_integrity=True)
        a=CONTROL[CONTROL['sample'].isin(LABELS)]
    a=primary(a)
    a=a[(a['sample'].eq('held')|a['mode'].eq('joint_multi_epoch'))&
        (~a['sample'].eq('test')|a.r.lt(21))]
    f=f[f.sid.isin(a.index)].copy()
    assert f.sid.nunique()==len(a)
    flow['joint']=len(a)
    file=B/'v2.9/private_pilot.parquet'
    sign['pilot']=digest(file)
    assert sign['pilot']==read_summary(B/'v2.9/pilot.json')['sha']
    prev=pd.read_parquet(file,columns=['physical_id','detection_id'],
            filters=[('role','=','train'),('night_test','=',False),('cell_test','=',False)],use_threads=False)
    overlap=f.physical_id.isin(prev.physical_id)|f.detection_id.isin(prev.detection_id)
    out=f.sid.isin(f.loc[overlap,'sid'])
    flow['excluded']=f[out].groupby('sample').sid.nunique().to_dict()
    f=f[~out].reset_index(drop=True)
    if stage=='extra':
        import duckdb
        refs=read_summary(B/'v2.7/main-production/adopted_reference.json')['components']
        held=f[f['sample'].eq('held')]
        assert held.physical_id.str.startswith('gal:').all()
        with duckdb.connect() as con:
            con.execute('set threads=5')
            for k,g in held.groupby('component'):
                path=B/refs[int(k)]['folder']/'private_reference_index.parquet'
                ids=pd.DataFrame(dict(tag=g.physical_id.str.slice(4).unique()))
                con.register('h',ids)
                assert not con.execute('SELECT count(*) FROM read_parquet(?) SEMI JOIN h ON cast(reference AS VARCHAR)=tag',
                                       [str(path)]).fetchone()[0]
        flow.update(held_checked=held.sid.nunique(),active_reference_matches=0)
        sd=f.kind.eq('APO/r')
        u=f.drop_duplicates('sid').set_index('sid')[['sample','r']]
        for kind,key,mask in [('run','newrun',sd),('night','newnight',~sd),('exposure','newgroup',~sd)]:
            u[kind]=f[key][mask].groupby(f.sid[mask]).all()
        u['independent']=u.run&u.night&u.exposure
        u['faint']=u.r.ge(22)
        flow['novel_support']=u.groupby('sample').sum(numeric_only=True).drop(columns=['r']).to_dict('index')
    assert f.groupby('sid')[['origin','component','physical_id']].nunique().eq(1).all().all()
    sign['members']=hashlib.sha256(pd.util.hash_pandas_object(f[['physical_id','detection_id','group']],index=False).values.tobytes()).hexdigest()
    return f,flow


def fit(stage):
    global F,SETS,SIGN,TMP
    src=ROOTS[stage]/'private_join.parquet'
    grid.D=D if stage=='extra' else frozen.D
    grid.LOOKUP.clear()
    field=read_summary(grid.D/'field.json')
    sign=dict(stage=stage,source=digest(src),base=old.BASE,field=digest(grid.D/'field.json'),
              protocol=digest(Path('docs/protocol_v218.md')),
              code=[digest(Path(x.__file__)) for x in (grid,old,frozen,old.var,old.ker,sys.modules[__name__])])
    assert field['base']==old.BASE and sign['source'] in field['sources']
    files=[D/f'private_{stage}_{tag}.parquet' for tag in ('pm','visits')]
    note=D/f'audit_{stage}.json'
    if note.exists():
        info=read_summary(note)
        assert all(info['sign'][k]==v for k,v in sign.items())
        assert list(map(digest,files))==info['sha']
        return
    F,flow=prepare(stage,src,sign)
    SIGN=hashlib.sha256(repr(sign).encode()).hexdigest()
    TMP=D/('tracks-'+stage+'-'+SIGN[:12])
    TMP.mkdir(exist_ok=True)
    print('locked',stage,SIGN,len(F),F.sid.nunique(),flush=True)
    for k in F.component.unique():grid.prepare_lookup(k)
    SETS={}
    sid=F.sid.to_numpy()
    for name,i in F.groupby('origin').indices.items():
        ns=max(1,int(np.ceil(len(i)/14000)))
        for q,x in enumerate(pd.Series(sid[i]).groupby(sid[i]%ns).indices.values()):
            SETS[name+'_'+str(q)]=i[x]
    workers=max(1,min(34,len(SETS),int(os.environ['SLURM_CPUS_PER_TASK'])//2-4))
    with old.ProcessPoolExecutor(workers,mp_context=old.get_context('fork')) as pool:
        for i,_ in enumerate(pool.map(part,sorted(SETS,key=lambda n:-len(SETS[n])))):
            if i%30==0:print('tracks',stage,i,len(SETS),flush=True)
    for tag,path in zip(('pm','visits'),files):
        df=pd.concat((pd.read_parquet(TMP/(n+'_'+tag+'.parquet'),use_threads=False)
                     for n in sorted(SETS)),ignore_index=True)
        if tag=='pm':
            pm=df[df.task.eq('pm')]
            assert pm.sid.is_unique and pm.physical_id.is_unique
            assert len(pm)==F.sid.nunique() and pm.Tvisits.sum()==len(F)
            assert np.isfinite(df[['Te','Tn']]).all().all()
            if stage=='extra':
                flow['max_relative_J']=pm.jerr.max()
                assert pm.jerr.max()<1e-4,pm.jerr.max()
            flow.update(tasks=df.groupby(['task','sample']).size().unstack().fillna(0).to_dict('index'),
                        visits=len(F),origins=pm.origin.nunique(),tracks=len(pm),
                        max_dpm=pm.dpm.max() if stage!='extra' else None,max_dcov=pm.dcov.max() if stage!='extra' else None)
        else:
            assert len(df)==F['sample'].eq('test').sum()
        frozen.write_table(df,path)
        del df
    save_json(note,old.clean(dict(sign=sign,sha=list(map(digest,files)),flow=flow)))
    print('verified',stage,flow,flush=True)


def lock():
    from . import stellar_floor_v218 as floor
    p=D/'private_dev_visits.parquet'
    sha=digest(p)
    assert sha==read_summary(D/'audit_dev.json')['sha'][1]
    note=D/'noise.json'
    if note.exists():
        assert read_summary(note)['input']==sha
        return
    coeff=floor.train(pd.read_parquet(p,use_threads=False))
    save_json(note,old.clean(dict(input=sha,code=digest(Path(floor.__file__)),model=coeff)))
    print('locked floors',[(k,coeff[k]) for k in ('sdss','nsc','eta')],flush=True)


def run(stages):
    assert os.environ['SLURM_JOB_ID'] and digest(B/'v2.12/release.json')==old.BASE
    old.ker.ND=48
    old.prod.setup(B)
    for stage in stages:
        if stage!='dev':assert (D/'noise.json').exists()
        p=old.get_context('fork').Process(target=fit,args=(stage,))
        p.start()
        p.join()
        if p.exitcode:raise RuntimeError(f'{stage} replay failed')
        if stage=='dev':lock()


if __name__=='__main__':run(sys.argv[1:] or tuple(ROOTS))
