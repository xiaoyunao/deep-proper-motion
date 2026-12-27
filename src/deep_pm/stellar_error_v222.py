"""E0 vs E1 with physical deletions on the frozen point arrays."""
from . import stellar_stats_v222 as q
from .stellar_stats_v222 import *

def run(stage):
    read(stage)
    g=st.G
    x=st.X
    a=q.FULL['cov'][...,[1,1,3],[1,3,3]]
    q.VAR=a
    y=x[:,:,:2];v=x[:,:,2:5]
    par=np.asarray(read_summary(D/'errors_dev.json')['fit'])
    scale=np.broadcast_to(par,(len(g),*par.shape)).copy()
    ids=g[g.role.eq('QSO')&g.r.ge(21)&g.r.lt(23)].copy()
    ids['bin']=np.floor(ids.r)
    if stage=='dev':
        for field in ids.origin.unique():
            scale[g.origin==field]=estim(ids[ids.origin!=field])
    v1=v+np.einsum('nkj,nkjb->nkb',scale-1,a[:,:,:3])
    result={}
    for label,t in [('test',g[g.role.eq('test')]),('held',g[g.role.eq('held')])]+[(str(i),ids[ids.bin==i]) for i in (21,22)]:
        if len(t)<5:continue
        i=t.index
        scores=[]
        for V in [v,v1]:
            nll,r=score(y[i],V[i])
            z=abs(y[i])/np.sqrt(V[i][:,:,[0,2]])
            scores.append(np.concatenate([nll[...,None],100*(z<=1),100*(z<=2),100*(r[...,None]<=-2*np.log([.32,.05]))],axis=2))
        sc=np.array(scores)
        def stats(s):
            a=sc[:,s].mean(1)
            a[:,:,1:]=np.abs(a[:,:,1:]-[68.27,68.27,95.45,95.45,68,95])
            return a[1]-a[0]
        point=stats(np.arange(len(i)))
        bounds=[];sens={}
        for col,x0 in zip(st.groups,st.splits(t)):
            bounds.append(delete_center(point,[stats(x0!=j) for j in np.unique(x0)]) if x0.max()>=4 else None)
        for col in ['allruns','allnights']:
            z=[stats(np.delete(np.arange(len(i)),j)) for j in last.groups(t,col) if len(i)-len(j)>=5]
            if z:sens[col]=[len(z),np.min(z,0),np.max(z,0)]
        result[label]=dict(delta=point,ci=env(bounds),sensitivity=sens)
    note=read_summary(D/(stage+'.json'))
    sums=[]
    for i in range(note['blocks']):
        p=D/('private_'+note['signature']+'_%03d'%i)
        with np.load(p/'full.npz') as z:
            for k in ORDER:
                sums.append([prev.hashlib.sha256(z[k+j].tobytes()).hexdigest() for j in ['wt','state']])
    saved=key(sums)
    result.update(shared_state_and_weight_sha=saved,copies=1,point_delta=0,earliest_psd=np.linalg.eigvalsh(q.FULL['cov'].sum(2)).min())
    save_json(D/('audit_'+stage+'.json'),clean(result))
