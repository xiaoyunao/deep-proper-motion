"""One frozen scientific solution, outside production. Preserve actual motion separately from comparison residuals."""
from .stellar_stats_v221 import *
from .unified_fit_v212 import fit as production

def task(arg):
    k,i=arg
    g=F.iloc[i].sort_values(['sid','observation_time']).reset_index(drop=True)
    m=old.prod.CTX[1][k]
    y,t,c,j,d,p=old.apply(g,m,old.prod.CTX[2])
    gi=g.gi0.to_numpy(int)
    y-=m[2][gi]-old.prod.CTX[-1][k][2][gi]
    assert abs(y-g[['jx','jy']].values).max()<1.e-5
    assert np.isfinite(p).all() or not np.any(np.isnan(p)&g.chrom.values[:,None,None])
    r=m[3][gi]
    out=[]
    sd=g.kind.eq('APO/r').values
    names=g.group.values
    runs=g.group.str.rsplit(':',n=1).str[0].values
    night=g.night.values
    roles=g.role.values
    for sid,idx in g.groupby('sid').indices.items():
        first=idx[0]
        q=production(y[idx],t[idx],c[idx],j[idx],sd[idx],names[idx],m[0],r[idx],d[idx],np.nan_to_num(p[idx]))
        y1=y[idx]
        v=np.full((2,2),np.nan)
        if roles[first]=='ordinary':
            early=sd[idx]
            samples=[np.unique(a[mask],return_inverse=True)[1] for a,mask in [(runs[idx],early),(night[idx],~early)]]
            if min(z.max() for z in samples)>0:
                split=np.zeros(len(idx),int)
                split[early],split[~early]=[z%2 for z in samples]
                for h in [0,1]:
                    s=idx[split==h]
                    if np.ptp(t[s])>=.5:v[h]=old.trial(t[s],y[s],c[s],m[0])[1]
        out.append((sid,*q[:5],*list((v[1]-v[0])/np.sqrt(2))))
    return pd.DataFrame(out,columns='sid ra_deg dec_deg pmra pmdec cov4 split_e split_n'.split())

def release(stage):
    global F
    f=panel(stage)
    load_stage(stage)
    g=st.G
    F=f[f.sid.isin(g.sid)].reset_index(drop=True)
    pieces=list(F.groupby(['origin','component']).indices.items())
    with old.ProcessPoolExecutor(max_workers=12,mp_context=old.get_context('fork')) as ex:
        table=pd.concat(ex.map(task,[(k,i) for (o,k),i in pieces]))
    g=g.join(table.set_index('sid',verify_integrity=True),on='sid')
    assert g.physical_id.is_unique and len(table)==len(g)
    cov=np.stack(g.cov4).reshape(-1,4,4)
    assert np.linalg.eigvalsh(cov).min()>0
    pm=g[['pmra','pmdec']].to_numpy()
    comp=st.X[:,0,:2].copy()
    ext=g.role.isin(['GPS1+','HLC'])
    comp[ext]+=F.drop_duplicates('sid').set_index('sid').loc[g.sid[ext],['other_e','other_n']].to_numpy()
    control=~g.role.eq('test')
    err=np.abs(pm[control]-comp[control]).max()
    matrix=cov[:,[1,1,3],[1,3,3]].copy()
    matrix[ext,0]+=g.error_e[ext].values**2;matrix[ext,2]+=g.error_n[ext].values**2
    verr=np.nanmax(abs(matrix[control]-st.X[control,0,2:5]))
    assert err<1.e-5 and verr<1.e-5 and np.isfinite(pm).all()
    out=dict(source=digest(prev.D/'private_lock.parquet' if stage in ['dev','eval'] else D/'private_lock.parquet'),
        stamp=digest(D/f'private_index_{stage}.json'),n=len(g),visits=len(F),actual_error=err,covariance_error=verr,
        signed=sign(g[['physical_id','role','sid']]),repeated={})
    g['res_e'],g['res_n']=st.X[:,0,:2].T
    for l,h in [(21,22),(22,23),(23,23.5)]:
        a=g[g.role.eq('ordinary')&g.r.ge(l)&g.r.lt(h)]
        t=a[a.split_e.notna()]
        out['repeated'][l]=dict(parent=len(a),n=len(t),blocks=t.origin.nunique(),P68=np.percentile(np.hypot(t.split_e,t.split_n),68) if len(t)>=5 else None)
    dest=D/f'private_J_{stage}.parquet'
    assert not dest.exists()
    g['physical_id sid role r obs_gi visits allruns allnights span ra_deg dec_deg pmra pmdec cov4 res_e res_n split_e split_n'.split()].to_parquet(dest,index=False)
    out['sha']=digest(dest)
    save_json(D/f'J_{stage}.json',clean(out))
if __name__=='__main__':
    for s in sys.argv[1:]:release(s)
