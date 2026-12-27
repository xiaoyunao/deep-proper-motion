"""Effective early leverage from the original reference normal equations."""
from .stellar_work_v222 import *
from .zero_point import read_checkpoint
from scipy.spatial import cKDTree

def early():
    a=base.panel('dev')
    f=a[a.role.eq('QSO')&a.component.eq(0)]
    k=0
    e=f[f.kind.eq('APO/r')]
    field=grid.D/'private_0_ref.parquet'
    names=e.group.value_counts().index[:12]
    print('load',len(names))
    assert digest(field)==read_summary(grid.D/'field.json')['components']['0']['private_table_sha']
    z=pd.read_parquet(field,filters=[('group','in',names.tolist())])
    print('references',len(z))
    root=B/'v2.12/production/reference/component-0000'
    ptr,j,p=[np.load(root/(q+'.npy'),mmap_mode='r') for q in ('ptr','groups','precision')]
    robust=read_checkpoint(root/'checkpoints/robust.npz')['weight']
    model=old.prod.CTX[1][k]
    sd=np.array([n.startswith('SDSS:') for n in model[1]])
    rid=z.sid.unique()
    length=ptr[rid+1]-ptr[rid]
    ix=np.cumsum(length)-length
    rows=np.arange(sum(length))+np.repeat(ptr[rid]-ix,length)
    w=p[rows][:,[0,1,1,2]].reshape(-1,2,2)*robust[rows,None,None] if robust.ndim==1 else None
    allw=np.add.reduceat(w,ix)
    fw=np.add.reduceat(w*sd[j[rows],None,None],ix)
    basis=native(z.drop_duplicates('sid').assign(component=k))
    frac=np.linalg.solve(basis,np.linalg.solve(allw,fw)@basis)
    response=frac[pd.Index(rid).get_indexer(z.sid)]
    # Matrix F applied to an injected early-only displacement.
    I=np.eye(2)
    up=np.linalg.solve(basis, np.linalg.solve(allw,(allw-fw)@basis))
    err=abs(I-up-frac).max()
    stats=[]
    tab=grid.LOOKUP[k]
    for group in names:
        g=z[z.group==group];t=e[e.group==group]
        key0=np.unique(np.concatenate([q for q,_ in grid.corners(t.ra_deg.values,t.dec_deg.values,t.gi0.values)]))
        b=grid.sky_basis(g.ra_deg.values,g.dec_deg.values)
        nodes=grid.nodes(key0)
        vals=grid.kernel(nodes,b,g.q.values,g[['e','n']].values)
        ref=tab[1][np.searchsorted(tab[0],key0),0]
        pairs=cKDTree(nodes[:,0]).sparse_distance_matrix(cKDTree(b[:,0]),2*np.sin(np.deg2rad(.15)),output_type='coo_matrix')
        wt=g.q.values[pairs.col]*np.maximum(0.,1.-(np.rad2deg(2*np.arcsin(pairs.data/2))/.3)**2)**2
        H=sp.csr_matrix((wt,(pairs.row,pairs.col)),shape=(len(key0),len(g)))
        q=np.asarray(H.sum(1)).ravel()
        ne=q*q/np.maximum(H.multiply(H).sum(1).A1,1e-30)
        U=response[z.index.get_indexer(g.index)]
        eff=(H@U.reshape(len(g),4))/np.maximum(q[:,None],1e-30)
        bins=np.array([np.searchsorted(key0,q) for q,_ in grid.corners(t.ra_deg.values,t.dec_deg.values,t.gi0.values)])
        weights=np.array([v for _,v in grid.corners(t.ra_deg.values,t.dec_deg.values,t.gi0.values)])
        est=(eff[bins]*weights[:,:,None]).sum(0)
        for i,x in enumerate(t.sid):
            stats.append([x,len(g),np.max(abs(vals-ref)),np.mean(ne[bins[:,i]]),np.mean((q/(q+1/900))[bins[:,i]]),*est[i]])
    table=pd.DataFrame(stats,columns=['sid','n','error','neff','shrink','fe','fen','fne','fn']).groupby('sid').mean()
    t=f[f.sid.isin(table.index)]
    table['run']=t[t.kind.eq('APO/r')].group.groupby(t.sid).nunique()
    table['span']=t.groupby('sid').observation_time.agg(lambda a:np.ptp(a.values)/365.25)
    w=t.assign(q=1/(2500+.5*(t.sigma_east_mas**2+t.sigma_north_mas**2)))
    for cam in BANDS:
        table[cam]=(w[w.kind.eq(cam)].groupby('sid').q.sum()/w.groupby('sid').q.sum()).fillna(0)
    times=[]
    for i in range(7):
        row=[]
        for g in [f,e]:
            start=time.monotonic()
            xx,yy=grid.lookup(g,0)
            row.append([time.monotonic()-start,xx.nbytes+yy.nbytes])
        times.append(row)
    save_json(D/'early.json',clean(dict(targets=len(table),groups=len(names),galaxies=len(rid),identity=err,
        error=table.error.max(),keys=list(table.columns),timing=times,frac=np.percentile(frac,[5,50,95],0),
        regimes=[dict(n=len(v),q=np.percentile(v,[5,50,95],0)) for _,v in table.groupby(table.run>1) if len(v)>=5],
        corr=table.corr().loc[['fe','fn']].values)))
if __name__=='__main__':early()
