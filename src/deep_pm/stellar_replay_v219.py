"""Read fixed supports. Reproduce J influence for conditional position predictions.
T is replayed only for missing 48-draw vectors or for the one sealed readout.
"""
import os,hashlib
from pathlib import Path
import pandas as pd
import numpy as np
from . import stellar_fit_v218 as archive
from .stellar_fit_v218 import old, grid, frozen, predict, B
from .io import save_json,read_summary,digest
from .unified_model_v212 import clean

D=B/'v2.19'
COLS=('physical_id detection_id sid sample origin mode zone r pointlike error_e error_n other_e '
      'other_n refmag component group night kind observation_time gid ra_deg dec_deg '
      'sigma_east_mas sigma_north_mas gi0 obs_gi sec_z ze zn chrom magok p22 magnitude_error_median '
      'cx cy jx jy dxe dxn je jn px').split()+list(old.GP)


def evaluate(g,k):
    old.setup_targets(g)
    m=old.prod.CTX[1][k]
    base,t,c,j,d,photo=old.apply(g,m,old.prod.CTX[2])
    gi=g.gi0.to_numpy(int)
    y=old.ker.xy(g,'j')
    np.testing.assert_allclose(base-(m[2][gi]-old.prod.CTX[-1][k][2][gi]),y,rtol=0,atol=1e-5)
    noise=m[3][gi]
    prior=j@g[old.GP].to_numpy().reshape(-1,2,5)
    truth=g[['dxe','dxn']].to_numpy()
    ext=g[['other_e','other_n']].to_numpy()
    data={key:g[key].to_numpy() for key in frozen.DATA}
    runs=g.group.str.rsplit(':',n=1).str[0].to_numpy()
    src=g.drop_duplicates('sid')
    hashes=pd.util.hash_pandas_object(src.physical_id,index=False).to_numpy()
    idx=np.r_[src.index,len(g)]
    a=src[['sid','physical_id','origin','sample','component','mode','zone','pointlike','obs_gi',
           'r','refmag','other_e','other_n','error_e','error_n','ra_deg','dec_deg','px']].copy()
    a=a.rename(columns={'ra_deg':'ra','dec_deg':'dec','obs_gi':'color'})
    z=old.prod.REG[g.origin.iat[0]]['spec']
    a['edge']=np.minimum.reduce([(a.ra-z['ra'][0])%360,(z['ra'][1]-a.ra)%360,
                                 a.dec-z['dec'][0],z['dec'][1]-a.dec])
    a['collision']=False  # Per-track, verified by the global detection uniqueness assertion.
    a['strict']=a['joint']=True
    records=[]
    tests=[]
    for b,(lo,hi) in enumerate(zip(idx,idx[1:])):
        s=slice(lo,hi)
        gg={key:v[s] for key,v in data.items()}
        lab=gg['sample'][0]
        sid=gg['sid'][0]
        early=gg['kind']=='APO/r'
        night=gg['night']
        late=~early
        assert early.any() and late.any()
        fit,pm,H=old.trial(t[s],y[s],c[s],m[0],truth[s] if lab=='test' else None)
        e=old.var.variance(gg,t[s],fit,H,j[s],noise[s],d[s],photo[s],prior[s] if lab=='test' else None,{})
        if lab in ('HLC','GPS1+'):pm=pm-ext[lo]
        A=np.einsum('pni,nij->pnj',H,j[s])
        power=np.linalg.norm(A,axis=(0,2))
        pick=np.argmax(power*late)
        rec=dict(sid=sid,Je=pm[0],Jn=pm[1],Jse=np.sqrt(e['cov'][0]),Jsn=np.sqrt(e['cov'][3]),
                 Jcov=e['cov'],Jdraw=e['draw'],span=np.ptp(t[s]),nruns=len(set(runs[s][early])),
                 nnights=len(set(night[late])),early=runs[s][early][0],late=night[late][-1],
                 dom=gg['kind'][pick],raw=np.hypot(gg['sigma_east_mas'][pick],gg['sigma_north_mas'][pick])/np.sqrt(2),
                 lever=power.max()/power.sum(),visits=hi-lo)
        if lab not in ('test','held'):
            motion=pm+ext[lo] if lab in ('HLC','GPS1+') else pm
            rec['jerr']=np.linalg.norm(motion-src.iloc[b][['je','jn']].to_numpy(float))/max(1.,np.linalg.norm(motion))
        records.append(rec)
        if STAGE=='seal':continue
        for task in ('sdss','nsc'):
            h=predict(t[s],y[s],c[s],j[s],noise[s]+d[s],photo[s],early,night,runs[s],int(hashes[b]),task=='sdss')
            if h:tests.append(dict(sid=sid,task=task,Je=h['Te'],Jn=h['Tn'],Jcov=h['W']))
    a=a.merge(pd.DataFrame(records),on='sid',validate='1:1')
    if STAGE in ('extra','seal'):
        sel=g['sample'].isin(['QSO','held']) if STAGE=='extra' else np.ones(len(g),bool)
        if sel.any():
            q=frozen.transported(g[sel].reset_index(drop=True),k,grid.lookup)
            a=a.merge(q[['sid','Te','Tn','Tse','Tsn','Tcov','Tdraw']],on='sid',how='left',validate='1:1')
    return a,pd.DataFrame(tests,columns=['sid','task','Je','Jn','Jcov'])


def part(name):
    r=TMP/(name+'.json')
    files=[TMP/(name+'_'+x+'.parquet') for x in ('pm','pred')]
    if r.is_file():
        assert read_summary(r)==dict(signature=SIGN,sha=list(map(digest,files)))
        return
    tasks=[]
    for k,g in F.iloc[SETS[name]].groupby('component'):
        tasks.append(evaluate(g.sort_values(['sid','observation_time']).reset_index(drop=True),k))
    for file,items in zip(files,zip(*tasks)):
        frozen.write_table(pd.concat(items,ignore_index=True),file)
    save_json(r,dict(signature=SIGN,sha=list(map(digest,files))))


def attributes(name):
    root=B/'v2.12/production/delta'
    path=root/(name+'.parquet')
    assert digest(path)==read_summary(path.with_suffix('.json'))['sha']
    vals=pd.read_parquet(path,columns=['physical_id','n_core','n_k','n_l','n_m'],use_threads=False)
    src=B/'v2.7/main-production/origins'/path.name
    assert digest(src)==read_summary(src.with_suffix('.json'))[src.name]
    nb=pd.read_parquet(src,columns=['physical_id','has_neighbour_competition'],use_threads=False)
    gal=B/'v2.6/visits'/path.name
    f=pd.read_parquet(gal,columns=['reference','is_holdout'],use_threads=False)
    vals=vals[vals.physical_id.isin(IDS[name])]
    out=vals.merge(nb,on='physical_id',validate='1:1')
    spec=old.prod.REG[name]['spec']
    area=(spec['ra'][1]-spec['ra'][0])%360*np.diff(np.sin(np.deg2rad(spec['dec'])))[0]*180/np.pi
    return out.assign(density=f.reference[~f.is_holdout].nunique()/area)


def replay(stage):
    global F,SETS,SIGN,TMP,STAGE,IDS
    STAGE=stage
    old.ker.ND=48
    old.MODEL={}
    old.prod.setup(B)
    src=(D/'extra' if stage=='seal' else archive.ROOTS[stage])/'private_join.parquet'
    sign=dict(source=digest(src),code=digest(Path(__file__)),protocol=digest(Path('docs/protocol_v219.md')),base=old.BASE)
    grid.D=D if stage=='seal' else archive.D
    grid.LOOKUP.clear()
    path=D/f'private_{stage}.parquet'
    pred=D/f'private_{stage}_pred.parquet'
    rec=D/f'replay_{stage}.json'
    if rec.exists():
        assert read_summary(rec)['sha']==digest(path)
        return
    if stage=='seal':
        sel=D/'private_frozen.parquet'
        sign['list']=digest(sel)
        assert sign['list']==read_summary(D/'isolation.json')['list']
        locked=pd.read_parquet(sel)
        assert sign['source']==read_summary(D/'intake.json')['sha']
    else:
        note=read_summary(archive.D/f'audit_{stage}.json')
        assert note['sign']['source']==sign['source']
        pm=archive.D/f'private_{stage}_pm.parquet'
        assert digest(pm)==note['sha'][0]
        sign['control']=note['sha'][0]
        locked=pd.read_parquet(pm,filters=[('task','=','pm')]).set_index('sid',verify_integrity=True)
    F=pd.read_parquet(src,columns=COLS,filters=[('sample','in',archive.LABELS)],use_threads=False)
    assert F.detection_id.is_unique
    F=F[F.sid.isin(locked.index)].reset_index(drop=True)
    assert F.sid.nunique()==len(locked)
    sign['members']=hashlib.sha256(pd.util.hash_pandas_object(F[['physical_id','detection_id','group']],index=False).values.tobytes()).hexdigest()
    if stage!='seal':assert sign['members']==note['sign']['members']
    if stage in ('seal','extra'):
        assert sign['source'] in read_summary(grid.D/'field.json')['sources']
        sign['field']=digest(grid.D/'field.json')
        for k in F.component.unique():grid.prepare_lookup(k)
    SIGN=hashlib.sha256(repr(sign).encode()).hexdigest()
    TMP=D/f'tracks-{stage}-{SIGN[:12]}'
    TMP.mkdir(exist_ok=True)
    SETS={}
    sid=F.sid.to_numpy()
    for name,i in F.groupby('origin').indices.items():
        ns=max(1,int(np.ceil(len(i)/15000)))
        for q,x in enumerate(pd.Series(sid[i]).groupby(sid[i]%ns).indices.values()):
            SETS[name+'_'+str(q)]=i[x]
    print('locked',stage,len(F),len(locked),len(SETS),flush=True)
    workers=max(1,min(30,len(SETS),int(os.environ['SLURM_CPUS_PER_TASK'])//2-4))
    with old.ProcessPoolExecutor(workers,mp_context=old.get_context('fork')) as pool:
        for i,_ in enumerate(pool.map(part,sorted(SETS,key=lambda n:-len(SETS[n])))):
            if i%80==0:print('replay',stage,i,flush=True)
    nvis=len(F)
    del F
    def concat(tag):
        return pd.concat((pd.read_parquet(TMP/(n+'_'+tag+'.parquet'),use_threads=False)
                          for n in sorted(SETS)),ignore_index=True)
    a=concat('pm')
    assert a.sid.is_unique and a.physical_id.is_unique and len(a)==len(locked) and a.visits.sum()==nvis
    assert a.jerr.max()<1e-4
    cols=['Je','Jn','Jse','Jsn']
    audit={'max_relative_J':a.jerr.max(),'n':len(a),'nvis':nvis,'collision':0}
    if stage!='seal':
        q=locked.loc[a.sid]
        assert np.array_equal(a.physical_id.to_numpy(),q.physical_id.to_numpy())
        delta=np.abs(a[cols].to_numpy()-q[cols].to_numpy()).max()
        audit['max_J_difference']=delta
        assert delta<1e-5,delta
        if stage!='extra':
            p=frozen.D/f'private_{stage}_fit.parquet'
            assert digest(p)==read_summary(frozen.D/f'{stage}_fit.json')['sha']
            fields=['Tdraw','Tcov','Ldraw','Lcov','Le','Ln','Te','Tn','Tse','Tsn']
            a=a.merge(pd.read_parquet(p,columns=['sid']+fields),on='sid',validate='1:1')
        else:
            z=a['sample'].isin(['QSO','held'])
            audit['max_T_difference']=np.abs(a.loc[z,['Te','Tn']].to_numpy()-q[['Te','Tn']].to_numpy()[z]).max()
            assert audit['max_T_difference']<1e-5
            for col in ['Te','Tn','Tse','Tsn']:a[col]=q[col].to_numpy()
        frozen.write_table(concat('pred'),pred)
        audit['pred']=digest(pred)
    else:
        a=a.merge(locked[['family','indep']],left_on='sid',right_index=True,validate='1:1')
    IDS={n:set(g.physical_id) for n,g in a.groupby('origin')}
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(5) as ex:
        attrs=pd.concat(ex.map(attributes,IDS))
    a=a.merge(attrs,on='physical_id',how='left',validate='1:1')
    audit['attrs']=a.n_core.notna().sum()
    gps=pd.read_parquet(B/'v2.11/private_GPS1+.parquet',columns=['matched','ground_id','source_flag'])
    a['input']=a.physical_id.map(gps[gps.matched].set_index('ground_id').source_flag)
    frozen.write_table(a,path)
    save_json(rec,clean(dict(sign=sign,sha=digest(path),**audit)))
    print('done',stage,len(a),flush=True)
