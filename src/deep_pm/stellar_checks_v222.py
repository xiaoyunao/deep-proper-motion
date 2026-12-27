from .stellar_work_v222 import *
from .stellar_stats_v220 import delete_center
def inspect(task):
    ix,k,ids=task
    g=DATA.iloc[ids]
    f=g[g.role.isin(['test','QSO','ordinary'])].sort_values(['sid','observation_time'])
    if not len(f):return [],[]
    sample=f.groupby('role').sid.unique()
    f=f[f.sid.isin(np.concatenate([s[:10] for s in sample]))].reset_index(drop=True)
    m=old.prod.CTX[1][k]
    _,t,c,p,_,_=old.apply(f,m,old.prod.CTX[2])
    path=saved(g.origin.iat[0],k)
    net=pickle.loads(path.read_bytes()) if path.exists() else (None,[])
    ctr=net[0] or tuple(f[['ra_deg','dec_deg']].median())
    kick=change(f,ctr)
    proj=modes(f,ctr)
    perturbation=np.zeros((4,len(f),2,6))
    for names,v,mat in net[1]:
        j=names.get_indexer(f.group)
        perturbation[:,j>=0]=mat[:,j[j>=0]]
    rows=[];fd=[]
    for label,u,n,ph in versions(f,k,net):
        if label=='T10':early=n
        if label=='T01':continue
        for hh in ([2,3] if label=='HGaia' else [HH.index(label) if label in HH else None]):
            for i in f.groupby('sid').indices.values():
                role=f.role.iloc[i[0]]
                tag='mismatch' if hh==3 else label
                a=u[i]
                fit,_,H=old.trial(t[i],a,c[i],m[0])
                def motion(x,fix=False):
                    q=old.fit_vector_motion(x,t[i],c[i],2015.5,frozen_weight=fit.weight if fix else None)
                    return old.icrs_motion(*q.coeff,m[0])['pm_icrs_masyr']
                for axis in range(2):
                    for mode,amp in enumerate(proj[i[0]]):
                        m0=axis*3+mode
                        b=kick[i,:,m0] if role!='QSO' else np.zeros_like(a)
                        if hh is not None:b=b-perturbation[hh,i,:,m0]
                        v=(motion(a+b)-motion(a-b))/2
                        rows.append((ix,tag,axis,mode,5*amp,v[axis],v[1-axis],role))
                if role=='test' and hh!=3 and i[0]==f.index[f.role=='test'][0]:
                    comps={'group':-m[3][f.gi0.to_numpy(int)[i],0],
                           'total':-n[i,0],'photo':-ph[i,:,0],'mag':-ph[i,:,1]}
                    if hh is not None:comps['network']=early[i,0]-n[i,0]
                    for name,d in comps.items():
                        ref=np.einsum('pni,ni->p',H,d)
                        for h in [.001,.002]:
                            def diff(fix):return abs((motion(a+h*d,fix)-motion(a-h*d,fix))/(2*h)-ref).max()
                            fd.append((tag,name,h,diff(True),diff(False)))
    return rows,fd
def injection(stage):
    global DATA
    DATA=base.panel(stage)
    chunks=[(i,k,v) for i,((o,k),v) in enumerate(DATA.groupby(['origin','component']).indices.items())]
    with old.ProcessPoolExecutor(max_workers=10,mp_context=old.get_context('fork')) as ex:
        rows,fd=zip(*ex.map(inspect,chunks))
    f=pd.DataFrame(sum(rows,[]),columns='block model axis gradient amp response cross role'.split())
    out={}
    for name,g in f.groupby(['model','axis','gradient']):
        q=g[g.role.ne('QSO')]
        def reg(a):
            return (a.amp@a[['response','cross']].values)/(a.amp@a.amp)
        v=reg(q)
        out[str(name)]=dict(n=len(q),blocks=q.block.nunique(),value=v,ci=delete_center(v,[reg(q[q.block!=b]) for b in q.block.unique()]),
            static=g.response[g.role=='QSO'].abs().max())
    f=pd.DataFrame(sum(fd,[]),columns='model mode h fixed free'.split())
    numeric={str(name):dict(n=len(g),errors=np.percentile(g[['fixed','free']],[50,95,100],axis=0),failed=int((g.fixed>1e-5).sum())) for name,g in f.groupby(['model','mode','h'])}
    save_json(D/('inject_'+stage+'.json'),clean(dict(motion=out,fd=numeric)))
if __name__=='__main__':
    from .stellar_dev_v222 import early
    for s in sys.argv[1:]:
        if s=='early':early()
        else:injection(s)
