from .stellar_work_v220 import *
import resource

def check():
    note=read_summary(D/'lock.json')
    f=pd.read_parquet(D/'private_lock.parquet',columns='split role physical_id detection_id group night observation_time fold nightfold skyfold sid'.split())
    assert len(f)==1420637 and f.physical_id.nunique()==50298 and f.detection_id.is_unique
    for (split,role),g in f.groupby(['split','role']):
        assert note['roles'][split+'/'+role]['hash']==[sign(g.drop_duplicates('sid').physical_id),sign(g[['physical_id','detection_id']]),sign(g[['group','night','observation_time']]),sign(g[['physical_id','fold','nightfold','skyfold']])]
    return note
if __name__=='__main__':
    t0=time.time()
    note=check()
    f=load('dev')
    par=read_summary(D/'train.json')
    setup=time.time()-t0
    count=0
    for (_,k),g in list(f[f.role.isin(['test','QSO'])].groupby(['origin','component']))[:2]:
        g=g.sort_values('sid').reset_index(drop=True)
        m=old.prod.CTX[1][k]
        base,t,c,j,_,_=old.apply(g,m,old.prod.CTX[2])
        for lab,(y,n,p) in layers(g,k,par,['J','T']):
            for s in g.groupby('sid').indices.values():
                fit,pm,H=old.trial(t[s],y[s],c[s],m[0])
                assert np.isfinite(np.cov(np.einsum('pni,ndi->dp',H,n[s]).T)).all()
                count+=1
    save_json(B/'v2.21/pilot.json',clean(dict(lock=note,seconds=setup,fit_seconds=time.time()-t0-setup,fits=count,rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)))
