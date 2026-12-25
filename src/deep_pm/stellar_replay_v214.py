"""Mechanism replay. The gauge is a translation in the parent tangent plane."""
from .stellar_compare_v213 import (W,B,OUT,GPATH,read_summary,save_json,digest,prod,component,years,
   jac,xy,fit_vector_motion,icrs_motion,np,pd,os,ProcessPoolExecutor,get_context,clean)
from .stellar_model_v213 import PROX, local
from .stellar_score_v213 import metrics
V=B/'v2.14'
def influence(t,x,cov,center):
    fit=fit_vector_motion(x,t,cov,2015.5)
    state=icrs_motion(*fit.coeff,center)
    r=np.einsum('ij,jna->ina',state['state_jacobian'][[1,3]],fit.influence)
    return r,state['pm_icrs_masyr']
def contrast(x,y,blocks):
    rng=np.random.default_rng(214)
    ix=list(pd.Series(np.arange(len(x))).groupby(blocks).indices.values())
    def estimate(x,y):
        beta=np.linalg.lstsq(np.c_[x,np.ones(len(x))],y,rcond=None)[0]
        return np.r_[beta,np.median(y-x),np.median(y),np.median(x)]
    boot=[]
    for _ in range(120):
        i=np.concatenate([ix[j] for j in rng.integers(len(ix),size=len(ix))])
        boot.append(estimate(x[i],y[i]))
    return dict(fit=estimate(x,y),interval=np.percentile(boot,[2.5,97.5],axis=0),blocks=len(ix))
def read(n):
    g=DATA.iloc[SETS[n]].sort_values(['sid','observation_time']).reset_index(drop=True)
    y=xy(g)-FR.loc[g.group,['Gx','Gy']].to_numpy()-component(g,MODEL)[0].sum(1)
    j=jac(g)
    t=years(g.observation_time)
    cov=j@(np.eye(2)*(2500+g[['sigma_east_mas','sigma_north_mas']].to_numpy()[:,None,:]**2))@j.transpose(0,2,1)
    bands=pd.Index(PROX).get_indexer(g.kind)
    assert min(bands)>=0
    changes={m:FR.loc[g.group,[m+'dx',m+'dy']].to_numpy() for m in 'AH'}
    idx=np.r_[g.drop_duplicates('sid').index,len(g)]
    out=[]
    for a,b in zip(idx,idx[1:]):
        sl=slice(a,b)
        R,pm=influence(t[sl],y[sl],cov[sl],prod.CTX[-1][g.component.iat[a]][0])
        row=[g.sid.iat[a],*pm]
        for m in 'AH':
            add=np.einsum('pni,ni->np',R,changes[m][sl])
            v=np.zeros((len(PROX),2))
            np.add.at(v,bands[sl],add)
            row.extend(v.ravel())
        out.append(row)
    return np.array(out)
def run():
    global FR,DATA,SETS,MODEL
    prod.setup(B)
    FR=pd.read_parquet(W/'private_refined.parquet')
    MODEL=read_summary(W/'model.json')['terms']
    assert digest(W/'private_refined.parquet')==read_summary(W/'refined.json')['sha']
    paths=sorted(OUT.glob('*.parquet'))
    assert len(paths)==137
    for p in paths:assert digest(p)==read_summary(p.with_suffix('.json'))['sha']
    a=pd.concat([pd.read_parquet(p) for p in paths],ignore_index=True)
    joint=a['mode'].str.startswith('joint',na=False)&a.zone.eq(3)
    held=a.bands.str.contains('APO/')&a.bands.str.contains('DECam|90Prime|Mosaic')&a.span.ge(1)
    a=a[np.where(a['sample'].eq('held'),held,joint)&a['sample'].isin(['QSO','held','test','GPS1+','HLC'])].set_index('sid')
    assert a.index.is_unique
    DATA=pd.read_parquet(GPATH,filters=[('sample','in',list(a['sample'].unique()))])
    DATA=DATA[DATA.sid.isin(a.index)]
    assert DATA.groupby('sid').group.size().reindex(a.index).eq(a.length).all()
    SETS=DATA.groupby('origin').indices
    r={'groups':{},'transfer':{},'g_modes':FR.conn.nunique()}
    for m in 'AH':
        raw=FR[['Gx','Gy']].to_numpy()-FR[[m+'x',m+'y']].to_numpy()
        adj=raw-pd.DataFrame(raw).groupby(FR.conn.to_numpy()).transform('median').to_numpy()
        FR[[m+'dx',m+'dy']]=adj
        FR[[m+'rx',m+'ry']]=raw
    d=DATA.drop_duplicates('group')
    for k,g in d.groupby('kind'):
        z=FR.loc[g.group]
        result={}
        for m in 'AH':
            for alg in ['d','r']:
                arr=local(g,z[[m+alg+'x',m+alg+'y']].to_numpy())
                result[m+alg]=np.percentile(arr,[10,50,90],axis=0)
        r['groups'][k]=dict(n=len(z),**result)
    print(len(a),len(DATA),len(SETS),flush=True)
    with ProcessPoolExecutor(24,mp_context=get_context('fork')) as pool:
        vals=np.concatenate(list(pool.map(read,SETS)))
    a=a.loc[vals[:,0].astype(int)]
    r['replay']=np.max(abs(vals[:,1:3]-a[['Gpme','Gpmn']].to_numpy()))
    assert r['replay']<1e-4
    parts=vals[:,3:].reshape(len(a),2,len(PROX),2)
    for label,ix in a.groupby('sample').indices.items():
        g=a.iloc[ix]
        ext=g[['other_e','other_n']].to_numpy() if label in ['HLC','GPS1+'] else 0.
        stats={m:metrics(g[[m+'e',m+'n']].to_numpy()-ext) for m in 'JGAH'}
        for i,m in enumerate('AH'):
            obs=g[[m+'pme',m+'pmn']].to_numpy()-g[['Gpme','Gpmn']].to_numpy()
            src=parts[ix,i]
            pred=src.sum(1)
            stats[m+'G']=dict(actual=metrics(obs),predicted=metrics(pred),residual=metrics(obs-pred),
                separate=stats[m]['median']-stats['G']['median'],fraction=np.median(abs(obs-pred),axis=0)/np.median(abs(obs),axis=0),
                east=contrast(pred[:,0],obs[:,0],g.origin.to_numpy()),north=contrast(pred[:,1],obs[:,1],g.origin.to_numpy()),
                late=metrics(src[:,1:].sum(1)),bands={k:dict(n=int((src[:,b]!=0).any(1).sum()),mean=np.mean(src[:,b],axis=0),
                median=np.median(src[:,b],axis=0)) for b,k in enumerate(PROX)})
            sky=g.assign(de=obs[:,0],dn=obs[:,1],px0=pred[:,0],py0=pred[:,1]).groupby('origin')
            stats[m+'G']['sky']=[list(h[['jra','jdec','de','dn','px0','py0','span']].median())+[len(h)] for _,h in sky if len(h)>=10]
        r['transfer'][label]=stats
    save_json(V/'replay.json',clean(r))
if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run()
