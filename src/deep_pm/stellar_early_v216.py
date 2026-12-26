"""P0/P2. One unaltered visit set, different network offsets. Private row outputs."""
import hashlib,sys
import pyarrow.parquet as pq
from .stellar_solve_v216 import (D,OUT,ker,prod,ProcessPoolExecutor,get_context,clean,
    pd,np,os,read_summary,save_json,digest,Path,B,V,O,BASE,setup_targets,apply)
from .stellar_compare_v213 import fit_vector_motion,icrs_motion,GP
from .stellar_final_v214 import matched,profile
from .stellar_intake_v215 import W
from . import stellar_variance_v216 as var

def history(f,dev):
    pool={k:set(f[k].dropna().unique()) for k in ['physical_id','gid','night','group']}
    old={k:set() for k in pool}
    runs=set()
    refs=set()
    for w in ([W,V] if dev else [W,V,O/'expanded']):
        for batch in pq.ParquetFile(w/'private_join.parquet').iter_batches(columns=list(pool),batch_size=500000):
            for k in old:
                values=batch.column(k).unique().to_pylist()
                if k=='group':runs.update(q.rsplit(':',1)[0] for q in values if q.startswith('SDSS:'))
                old[k].update(pool[k].intersection(values))
    f['newnight']=~f.night.isin(old['night'])
    f['newgroup']=~f.group.isin(old['group'])
    f['newrun']=~f.group.str.rsplit(':',n=1).str[0].isin(runs)
    known=f.physical_id.isin(old['physical_id'])|f.gid.fillna('').isin(old['gid']-{'',None})
    return ~known.groupby(f.sid).transform('any')

def solve_track(t,y,c,center):
    fit=fit_vector_motion(y,t,c,2015.5)
    state=icrs_motion(*fit.coeff,center)
    H=np.einsum('ij,jna->ina',state['state_jacobian'][[1,3]],fit.influence)
    return fit,state['pm_icrs_masyr'],H

def trial(t,y,c,center,truth=None):
    fit,pm,H=solve_track(t,y,c,center)
    if truth is not None:
        q=fit_vector_motion(truth,t,c,2015.5,frozen_weight=fit.weight)
        pm=pm-icrs_motion(*q.coeff,center)['pm_icrs_masyr']
    return fit,pm,H

def evalpart(g,k):
    g=g.sort_values(['sid','observation_time']).reset_index(drop=True)
    h=GR.reindex(g.group)
    setup_targets(g)
    m=prod.CTX[1][k]
    base,t,c,j,d,photo=apply(g,m,prod.CTX[2])
    gi=g.gi0.to_numpy(int)
    y=ker.xy(g,'j')
    np.testing.assert_allclose(base-(m[2][gi]-prod.CTX[-1][k][2][gi]),y,rtol=0,atol=1e-5)
    N={'J':m[3][gi]}
    X={'J':y}
    prior=j@g[GP].to_numpy().reshape(-1,2,5)
    truth=g[['dxe','dxn']].to_numpy()
    for mode in MODES[1:]:
        X[mode]=base-h[[mode+'x',mode+'y']].to_numpy()
        ok=h[mode+'draw'].notna().to_numpy()
        N[mode]=np.zeros_like(d)
        if ok.any():N[mode][ok]=np.stack(h[mode+'draw'][ok]).reshape(-1,48,2)
    src=g.drop_duplicates('sid')
    idx=np.r_[src.index,len(g)]
    out=src[['physical_id','sid','sample','origin','mode','zone','r','je','jn','pointlike','strict','triplet',
            'other_e','other_n','error_e','error_n','jsee','jsen','obs_gi','ra_deg','dec_deg','component']].reset_index(drop=True)
    out=out.rename(columns={'ra_deg':'ra','dec_deg':'dec','obs_gi':'color'})
    out['conn']=src.group.map(GR.conn).to_numpy()
    out['edge']=np.minimum.reduce([(out.ra-RA0[g.origin.iat[0]])%360,(RA1[g.origin.iat[0]]-out.ra)%360,
                                    out.dec-DEC0[g.origin.iat[0]],DEC1[g.origin.iat[0]]-out.dec])
    gb=g.groupby('sid',sort=False)
    sd=g.kind.eq('APO/r')
    out['early']=gb.group.first().str.rsplit(':',n=1).str[0].to_numpy()
    out['late']=gb.night.last().to_numpy()
    out['span']=(gb.observation_time.max()-gb.observation_time.min()).to_numpy()/365.25
    out['joint']=((sd.groupby(g.sid).any())&(~sd).groupby(g.sid).any()).to_numpy()
    for a,b,q in [('newrun','run',sd),('newgroup','camcol',sd),('newnight','night',~sd),('newgroup','exp',~sd)]:
        out[b]=g[a][q].groupby(g.sid[q]).all().reindex(src.sid,fill_value=False).to_numpy()
    out['indep']=out.run&out.night&out.exp
    out['weak']=h.Llast.gt(.1).to_numpy().astype(int) if len(out)==len(h) else h.Llast.gt(.1).groupby(g.sid.to_numpy()).any().to_numpy()
    data={key:g[key].to_numpy() for key in ['sid','sample','night','sigma_east_mas','sigma_north_mas','kind','r']}
    rec=[]
    early=sd.to_numpy()
    for b,(lo,hi) in enumerate(zip(idx,idx[1:])):
        s=slice(lo,hi)
        if hi-lo<2 or np.ptp(t[s])<=0:continue
        label=out['sample'].iat[b]
        row={'row':b}
        a=truth[s] if label=='test' else None
        ext=np.array([out.other_e.iat[b],out.other_n.iat[b]]) if label in ('HLC','GPS1+') else 0.
        gg={key:v[s] for key,v in data.items()}
        for mode in (MODES if out.triplet.iat[b] else 'JL'):
            fit,pm,u=trial(t[s],X[mode][s],c[s],m[0],a)
            e=var.variance(gg,t[s],fit,u,j[s],N[mode][s],d[s],photo[s],prior[s] if a is not None else None,MODEL)
            row.update({mode+key:v for key,v in e.items() if mode in 'JL' or key in ('draw','cov')})
            for l,axis in enumerate('en'):
                row[mode+axis]=(pm-ext)[l]
                row[mode+'s'+axis]=np.sqrt(e['cov'][3*l])
            if mode=='J':
                jpm=pm
                Dxy=X['L'][s]-y[s]
                mask=early[s]
                for tag,p in [('s',mask),('n',~mask)]:
                    row[tag+'pred']=np.einsum('pni,ni->p',u[:,p],Dxy[p])
                row['dom']=gg['kind'][np.argmax(np.linalg.norm(u@np.eye(2),axis=(0,2))*(~mask))]
                row['jerr']=float(np.linalg.norm(pm-[out.je.iat[b],out.jn.iat[b]])/max(1.,np.linalg.norm(pm))) if label not in ('test','held') else np.nan
                if DEV and out.joint.iat[b]:
                    for tag,p in [('s',mask),('n',~mask),('l',np.ones_like(mask))]:
                        for shift in ([0,10] if lo%10==0 else [0]):
                            if not shift and tag=='l':continue
                            z=y[s]+p[:,None]*(Dxy+[shift,-shift])
                            row[tag+str(shift)]=trial(t[s],z,c[s],m[0],a)[1]-jpm
                elif DEV:row['s0']=row['n0']=np.zeros(2)
            elif mode=='L':
                row['delta']=pm-jpm
        rec.append(row)
    return out.join(pd.DataFrame(rec).set_index('row'),how='inner') if rec else out.iloc[:0]

def part(n):
    path=TMP/(n+'.parquet')
    note=path.with_suffix('.json')
    if note.exists():
        assert digest(path)==read_summary(note)['sha'] and read_summary(note)['sign']==SIGN
        return
    rows=[evalpart(g,k) for k,g in F.iloc[SETS[n]].groupby('component')]
    pd.concat(rows,ignore_index=True).to_parquet(path,index=False)
    save_json(note,dict(sha=digest(path),sign=SIGN))

def run(stage):
    global F,GR,SETS,SIGN,TMP,MODEL,DEV,MODES,RA0,RA1,DEC0,DEC1
    assert os.getenv('SLURM_JOB_ID') and digest(B/'v2.12/release.json')==BASE
    ker.ND=48
    prod.setup(B)
    RA0,RA1,DEC0,DEC1=({n:a['spec'][ax][i] for n,a in prod.REG.items()} for ax in ['ra','dec'] for i in [0,1])
    DEV=stage=='dev'
    MODEL=None if DEV else read_summary(D/'training.json')
    src=(O/'expanded' if DEV else OUT)/'private_join.parquet'
    net=D/('private_'+stage+'_net.parquet')
    meta=read_summary(D/(stage+'_net.json'))
    assert digest(net)==meta['sha'] and digest(src)==meta['source']
    GR=pd.read_parquet(net)
    MODES='JLGAH' if 'common' in GR else 'JL'
    f=pd.read_parquet(src,filters=[('sample','in',['test','held','QSO','HLC','GPS1+','cluster'])])
    assert not f.detection_id.duplicated().any()
    f['strict']=matched(f,GR,'conn')
    f['triplet']=matched(f,GR,'common')&f.strict if 'common' in GR else False
    f['unseen']=history(f,DEV)
    if not DEV:
        cluster=pd.read_parquet(OUT/'private_cluster.parquet')
        keep=~f.origin.isin(cluster.cluster_core)|f['sample'].eq('cluster')
        f['unseen']=(f.unseen|f['sample'].eq('cluster'))&keep
    flow={}
    for k,g in f.groupby('sample'):
        a=g[g.unseen]
        flow[k]={t:profile(h) for t,h in [('all',g),('fresh',a),('JL',a[a.strict]),('joint_frame',a[a.triplet])]}
    F=f[f.strict&f.unseen].reset_index(drop=True)
    del f
    assert F.groupby('sid').origin.nunique().max()==1
    h=hashlib.sha256(pd.util.hash_pandas_object(F[['physical_id','group','detection_id','triplet']],index=False).values.tobytes()).hexdigest()
    signature=[digest(src),digest(net),h,digest(Path('docs/protocol_v216.md')),digest(Path(__file__)),digest(Path(var.__file__))]
    if not DEV:signature.append(digest(D/'training.json'))
    SIGN=hashlib.sha256(''.join(signature).encode()).hexdigest()
    save_json(D/('flow_'+stage+'.json'),clean(dict(signature=signature,flow=flow)))
    print('lock',SIGN,len(F),F.sid.nunique(),flush=True)
    TMP=D/('track-'+stage+'-'+SIGN[:12])
    TMP.mkdir(exist_ok=True)
    SETS={}
    sid=F.sid.to_numpy()
    for name,i in F.groupby('origin').indices.items():
        ns=max(1,int(np.ceil(len(i)/18000)))
        for q,x in enumerate(pd.Series(sid[i]).groupby(sid[i]%ns).indices.values()):SETS[name+'_'+str(q)]=i[x]
    with ProcessPoolExecutor(min(50,int(os.environ['SLURM_CPUS_PER_TASK'])//2),mp_context=get_context('fork')) as pool:
        for i,_ in enumerate(pool.map(part,sorted(SETS,key=lambda n:-len(SETS[n])))):
            if i%25==0:print('track',i,len(SETS),flush=True)
    df=pd.concat([pd.read_parquet(TMP/(n+'.parquet')) for n in sorted(SETS)],ignore_index=True)
    assert df.sid.is_unique and df.physical_id.is_unique
    print('fits',len(df),df.jerr.max(),flush=True)
    assert df.jerr.max()<1e-4
    path=D/('private_'+stage+'_fit.parquet')
    df.to_parquet(path,index=False)
    out=dict(signature=SIGN,sha=digest(path),tracks=len(df),max_rel=df.jerr.max())
    if DEV:
        a=pd.read_parquet(O/'private_motion.parquet')
        b=df.merge(a,on='sid',validate='1:1',suffixes=('','_old'))
        assert len(b)==len(a[a.strict])==len(df)
        err={m+axis:abs(b[m+axis]-b[m+axis+'_old']+b['other_'+axis].where(b['sample'].isin(['GPS1+','HLC']),0)).max() for m in 'JL' for axis in 'en'}
        out['replay']=err
        assert max(err.values())<1e-5
        save_json(D/'training.json',clean(var.train(df)))
    save_json(D/(stage+'_fit.json'),clean(out))
if __name__=='__main__':run(sys.argv[1])
