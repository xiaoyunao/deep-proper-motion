"""Only repair the network flagged by the predeclared derivative test. No new comparisons."""
from . import stellar_work_v222 as w, stellar_pair_v222 as h, stellar_stats_v222 as st
from . import stellar_final_v222 as final, stellar_checks_v222 as checks, stellar_error_v222 as err
from .stellar_pair_v222 import *
import pickle
normal=system
def centered(f,names,mode):
    if mode!='free':return normal(f,names,mode)
    # Reparameterize each free line by its own weighted mean epoch and scale.
    ids=pd.factorize(f.sid)[0]
    t=years(f.observation_time)-2015.5
    e=names.get_indexer(f.group)
    v=2500+f[['sigma_east_mas','sigma_north_mas']].to_numpy()**2
    j=native(f)
    w=1/((j**2*v[:,None,:]).sum(2).mean(1))
    t=t-(np.bincount(ids,w*t)/np.bincount(ids,w))[ids]
    t=t/np.maximum(np.sqrt(np.bincount(ids,w*t*t)/np.bincount(ids,w))[ids],1.e-14)
    E=sp.csr_matrix((np.ones(len(f)),(np.arange(len(f)),e)),shape=(len(f),len(names)))
    S=sp.csr_matrix((np.ones(len(f)),(np.arange(len(f)),ids)))
    W=sp.diags(w)
    U=sp.hstack([S,sp.diags(t)@S],format='csr')
    M=E.T@W-(E.T@W@U)@sp.diags(1/np.maximum((U.T@W@U).diagonal(),1.e-30))@(U.T@W)
    def rhs(y):
        a=y.reshape(len(f),-1)
        return M@(a-a[np.unique(ids,return_index=True)[1][ids]])
    return (M@E).toarray(),rhs,w,E

def run():
    root=D/'stable'
    root.mkdir(exist_ok=True)
    if not (root/'errors_dev.json').exists():(root/'errors_dev.json').symlink_to(D/'errors_dev.json')
    def path(o,k):return root/('private_net_'+key((o,k))[:22]+'.pkl')
    h.system=centered
    oldpath=w.saved
    w.saved=checks.saved=path
    w.D=final.D=st.D=err.D=checks.D=root
    changed=set()
    out={}
    for stage in ['eval','inside']:
        orig=read_summary(D/(stage+'.json'))
        F=w.DATA=base.panel(stage)
        w.ACTION=stage
        w.PRIOR=read_summary(base.D/(stage+'.json'))
        w.SIG=orig['signature']
        rows=[];counter=[]
        for i,((o,k),v) in enumerate(F.groupby(['origin','component']).indices.items()):
            bad=any(max(b['fd'])>1.e-5 for b in orig['frames'][i]['accepted'])
            if bad:changed.add((o,k))
            relative='private_'+w.SIG+'_%03d'%i
            folder=D/relative;dest=root/relative
            if (o,k) not in changed:
                if not dest.exists():dest.symlink_to(folder)
                if not path(o,k).exists() and oldpath(o,k).exists():path(o,k).symlink_to(oldpath(o,k))
                rows.append(read_summary(folder/'done.json'))
            else:
                z=w.piece((i,k,v));rows.append(z)
                for q in z['frames']['accepted']:assert max(q['fd'])<1.e-5
                def read(p):
                    a=pd.read_parquet(p/'pm')
                    return a[a.label=='Hfree'][['e','n']].values
                d=np.linalg.norm(read(dest)-read(folder),axis=1)
                counter.append([len(d),int((d>1.e-5).sum()),*np.percentile(d,[50,95,100])])
        print(stage,counter)
        out[stage]=dict(replayed=counter,previous=orig['files'])
        orig.update(frames=[r['frames'] for r in rows],records=[r['record'] for r in rows],files=key(str([r['sha'] for r in rows])))
        save_json(root/(stage+'.json'),clean(orig))
        st.calc(stage);st.errors(stage);st.historic(stage)
        err.run(stage);final.replay(stage)
        if stage=='eval':checks.injection(stage)
    save_json(root/'repair.json',clean(out))
if __name__=='__main__':run()
