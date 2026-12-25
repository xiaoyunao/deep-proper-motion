"""Matched operator interventions on the historical frames, no tuning."""
from .stellar_graph_v214 import SW,V,prod,B,digest,read_summary,clean,save_json,xy,jac,component,os,W,GPATH,np,pd,ProcessPoolExecutor,get_context
from .stellar_replay_v214 import influence,metrics,years,OUT
def one(n):
    g=DATA.iloc[SETS[n]].sort_values(['sid','observation_time']).reset_index(drop=True)
    j=jac(g)
    t=years(g.observation_time)
    cov=j@(np.eye(2)*(2500+g[['sigma_east_mas','sigma_north_mas']].to_numpy()[:,None,:]**2))@j.transpose(0,2,1)
    v=FR.loc[g.group]
    y=xy(g)-v[['Gx','Gy']].to_numpy()-component(g,MODEL)[0].sum(1)
    values=[]
    for m in 'AH':
        z=v[['Gx','Gy']].to_numpy()-v[[m+'x',m+'y']].to_numpy()
        values+=[z]+[z+v[['G'+k+'x','G'+k+'y']].to_numpy()-v[[m+k+'x',m+k+'y']].to_numpy() for k in SW]
    out=[]
    idx=np.r_[g.drop_duplicates('sid').index,len(g)]
    values=np.stack(values,axis=-1)
    for a,b in zip(idx,idx[1:]):
        sl=slice(a,b)
        R,_=influence(t[sl],y[sl],cov[sl],prod.CTX[-1][g.component.iat[a]][0])
        out.append([g.sid.iat[a],*np.einsum('pni,nik->kp',R,values[sl]).ravel()])
    return np.asarray(out)
def run():
    global DATA,SETS,FR,MODEL
    prod.setup(B)
    assert digest(V/'private_old.parquet')==read_summary(V/'old.json')['sha']
    FR=pd.read_parquet(V/'private_old.parquet')
    MODEL=read_summary(W/'model.json')['terms']
    a=pd.concat([pd.read_parquet(p) for p in OUT.glob('*.parquet')],ignore_index=True)
    joint=a['mode'].str.startswith('joint',na=False)&a.zone.eq(3)
    held=a.bands.str.contains('APO/')&a.bands.str.contains('DECam|90Prime|Mosaic')&a.span.ge(1)
    a=a[np.where(a['sample'].eq('held'),held,joint)&a['sample'].isin(['QSO','held','test','GPS1+','HLC'])].set_index('sid')
    DATA=pd.read_parquet(GPATH,filters=[('sample','in',list(a['sample'].unique()))])
    DATA=DATA[DATA.sid.isin(a.index)]
    assert DATA.group.isin(FR.index).all()
    SETS=DATA.groupby('origin').indices
    with ProcessPoolExecutor(32,mp_context=get_context('fork')) as pool:
        vals=np.concatenate(list(pool.map(one,SETS)))
    a=a.loc[vals[:,0].astype(int)]
    v=vals[:,1:].reshape(len(a),2,1+len(SW),2)
    res={}
    for sample,i in a.groupby('sample').indices.items():
        res[sample]={}
        for j,m in enumerate('AH'):
            d=v[i,j]
            res[sample][m]={k:dict(paired=metrics(d[:,l]),change=metrics(d[:,l]-d[:,0])) for l,k in enumerate(['full']+SW)}
    save_json(V/'switch.json',clean(res))
if __name__=='__main__':
    assert os.environ['SLURM_JOB_ID']
    run()
