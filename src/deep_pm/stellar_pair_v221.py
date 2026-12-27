"""Per-axis shifts and old/new overlap, including common early/late draws."""
from .stellar_stats_v221 import *

def read(stage):
    load_stage(stage)
    sg=read_summary(D/(stage+'.json'))
    linear=[]
    for i in range(sg['blocks']):
        base=D/('private_'+sg['signature']+'_%03d'%i)
        q=pd.read_parquet(base/'pm')
        ids=pd.read_parquet(base/'src').sid
        linear.append(q.set_index(['sid','label']).reindex(pd.MultiIndex.from_product([ids,FOUR]))[['le','ln']].values.reshape(len(ids),4,2))
    L=np.concatenate(linear)
    a=st.X[:,:4,:2]
    x=a-a[:,0:1]
    assert abs(factorial(L.transpose(1,0,2))[4]).max()<1.e-6
    s=st.SYN[:,:4].astype(float)
    s-=s.mean(2,keepdims=True)
    ar=s[:,1]-s[:,0]
    br=s[:,2]-s[:,0]
    cov=np.sum(ar*br,axis=1)/47
    out={}
    for lab,g in st.G.groupby('role'):
        for tag,t in [('all',g),('21',g[g.r.ge(21)&g.r.lt(22)]),('22',g[g.r.ge(22)&g.r.lt(23)])]:
            if len(t)<5:continue
            i=t.index
            mean=lambda y:y[i].mean(0)
            out[lab+tag]=dict(n=len(i),visits=t.visits.sum(),fixed=mean(L),actual=mean(x),
                rw_rms=np.sqrt(mean((x-L)**2)),change_rms=np.sqrt(mean(x*x)),opposite=mean((L[:,1]*L[:,2]<0).astype(float)),
                cross=mean(cov),regime=mean((x[:,1]*x[:,2]<0).astype(float)),
                interaction_rms=np.sqrt(mean((x[:,3]-x[:,1]-x[:,2])**2)),
                early_late=np.percentile(cov[i],[16,50,84],axis=0))
    if stage=='eval':
        from .stellar_final_v221 import fieldcheck
        chk.contrasts=contrasts
        for l,n in [(21,10),(22,5)]:
            d=st.G
            g=d[d.r.ge(l)&d.r.lt(l+1)&d.role.eq('QSO')&d.R.gt(0)&(abs(d.span-chk.REFSPAN)<=4)]
            out['fixed'+str(l)]=dict(aperture=chk.apertures(g,n),check=fieldcheck(g,n),n=len(g),span=chk.REFSPAN)
    save_json(D/('pair_'+stage+'.json'),clean(out))

if __name__=='__main__':
    for stage in sys.argv[1:]:
        if stage.startswith('final-'):
            from .stellar_final_v221 import extras,replay
            extras(stage[6:])
            replay(stage[6:])
        else:read(stage)
