"""One paired-frame calibration. No test outcomes enter this process."""
from .resolve_v226 import *
def locked():
    meta=read_summary(P/'lock.json')
    assert digest(P/'error.json')==meta['adopted']
    f=pd.read_parquet(verified(D/'final_roles.parquet',meta['samples']))
    f['sample']=f.role.where(~f.stage.eq('reserved'),'reserved')
    return f
def joinpm(f):
    out=[]
    locked=read_summary(P/'lock.json')
    for d in parts():
        h=solution(d)
        ids=set(f.loc[f.batch==int(d.name),'physical_id'])
        if not ids:continue
        q=pd.read_parquet(verified(h/'ground.parquet',locked['parts'][d.name]['hashes']['ground']),filters=[('physical_id','in',list(ids))])
        if (SOL/('base'+d.name)).exists():
            w=readfit(SOL/('base'+d.name),'ground')
            q=q.merge(w[['physical_id','E','N']].rename(columns={'E':'bE','N':'bN'}),on='physical_id')
        else:q['bE'],q['bN']=q.E,q.N
        out.append(q)
    r=f.merge(pd.concat(out,ignore_index=True),on='physical_id',validate='one_to_one')
    assert len(r)==len(f)
    return r
def labels(q):
    return pd.DataFrame(dict(m=q.half,col=pd.cut(q.obs_gi,[-np.inf,.5,1.5,np.inf],labels=False,right=False).fillna(-1),
        sky=q.fold,multi=(q.sdss_runs>1).astype(int),long=(q.span_years>=15).astype(int),cam=q.cam.fillna('unknown').astype(str)))
def balance(f):
    x=f[(f['sample']=='control')&f.pointlike].copy()
    stars=f[f['sample'].eq('star')]
    rows=[];out={}
    for mag in (21,22):
        a=x[x.mag.eq(mag)].copy()
        b=stars[stars.mag.eq(mag)]
        X=labels(a);Z=labels(b)
        ok=np.ones(len(X),bool);keep=np.ones(len(Z),bool)
        for k in X:
            ok&=X[k].isin(Z[k]).values
            keep&=Z[k].isin(X[k]).values
        x0=X[ok];z=Z[keep]
        base=a.ip[ok].to_numpy()
        target=b.ip[keep].to_numpy()
        w=base.copy()
        def distance(w):
            return {c:.5*(pd.Series(w/w.sum(),x0[c].values).groupby(level=0).sum().subtract(
                pd.Series(target/target.sum(),z[c].values).groupby(level=0).sum(),fill_value=0)).abs().sum() for c in x0}
        for _ in range(3):
            for c in x0:
                t=pd.Series(target/target.sum(),z[c].values).groupby(level=0).sum()
                d=pd.Series(w/w.sum(),x0[c].values).groupby(level=0).sum()
                a1=(t/d).reindex(x0[c]).fillna(0).values
                w=np.clip(w*a1,.2*base,5*base)
        y=a[ok].copy()
        y['wt']=.5*w/w.sum()
        rows.append(y[['physical_id','wt']])
        out[mag]=dict(original=len(a),retained=len(y),stars=[len(b),int(keep.sum())],missing=int(y.obs_gi.isna().sum()),
            ess=w.sum()**2/(w@w),max=w.max()/w.sum(),clip=int(((w/base<=.20001)|(w/base>=4.9999)).sum()),
            distance0=distance(base),distance=distance(w))
    return pd.concat(rows),out
def median_z(q,w=None):
    out=[]
    if w is None:w=q.wt.values
    for mag in (21,22):
        a=q.mag.values==mag
        if w[a].sum()<=0:return np.full(2,np.nan)
        out.append(w[a].sum())
    u=w/np.where(q.mag.values==21,out[0],out[1])
    return med(q[['E','N']].values,u)
def bag_z(q,levels,bag):
    ix=levels.get_indexer(q.coarse)
    w=q.wt.values
    m=q.mag.to_numpy()==21
    res=[]
    for b in np.array_split(bag,40):
        x=b[:,ix]*w
        x[:,m]/=np.maximum(x[:,m].sum(1)[:,None],1e-30)
        x[:,~m]/=np.maximum(x[:,~m].sum(1)[:,None],1e-30)
        vals=[]
        for k in ('E','N'):
            a=q[k].values;i=a.argsort()
            c=x[:,i].cumsum(1)
            vals.append(a[i[(c>=.5*c[:,[-1]]).argmax(1)]])
        res.append(np.array(vals).T)
    return np.vstack(res)
def main():
    check()
    f=locked()
    wt,stats=balance(f)
    ticket=pack(wt,D/'control_weights.parquet')
    q=joinpm(f[f.physical_id.isin(wt.physical_id)]).merge(wt,on='physical_id')
    assert (q['sample']=='control').all() and not q.confirmed.any()
    z=median_z(q)
    levels,bag=spatial_blocks(f)
    b=bag_z(q,levels,bag)
    signed=np.stack(q.response).reshape(-1,48,4)[:,:,[1,3]]
    x=q[['E','N']].values
    # Common-frame perturbations of exactly the frozen control statistic.
    delta=np.stack([med(x+signed[:,i],q.wt.values)-z for i in range(48)])
    sectors={}
    for i in range(5):
        held=np.flatnonzero((((hp.pix2ang(32,np.arange(hp.nside2npix(32)),lonlat=True)[0]+36)%360)//72)==i)
        adj=hp.get_all_neighbours(32,held).ravel()
        a=q[~q.cell.isin(np.r_[held,adj])]
        sectors[i]=[len(a),median_z(a)]
    u=q[['E','N']].values
    alternatives={}
    for k,w in [('raw',np.ones(len(q))),('equal_cell',1/q.groupby(['cell','mag']).physical_id.transform('size').to_numpy())]:
        alternatives[k]=median_z(q,w)
    idx=pd.read_parquet(A/'private_index.parquet',columns=['physical_id','ve','vn'],filters=[('physical_id','in',list(q.physical_id))])
    v=idx.set_index('physical_id').loc[q.physical_id]
    alternatives['J_precision']=median_z(q,1/(v.ve+v.vn).to_numpy())
    assert np.allclose(med(u-z,q.wt.values),0,atol=1e-6)
    np.savez(D/'cal.npz',z=z,draw=b,shared=delta)
    info=dict(input=digest(P/'lock.json'),version=ticket,sealed=digest(D/'cal.npz'),n=len(q),stats=stats,z=z,
        ci=ci(b),cov=np.cov(b.T),reference_cov=np.cov(delta.T),means=q.wt.values@u,
        alternative=alternatives,omit_buffered=sectors,max_change=max(abs(np.array(row[1])-z).max() for row in sectors.values()))
    seal('zero',info)
    trace('locked zero',z,len(q))
if __name__=='__main__':main()
