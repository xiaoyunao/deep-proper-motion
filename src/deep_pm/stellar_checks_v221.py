"""Fixed endpoints, symmetric tests from the locked input. No stellar contribution to J or T spatial reference."""
from .stellar_stats_v221 import *

def inspect(task):
    ix,k,ids=task
    g=DATA.iloc[ids]
    f=g[g.role.isin(['test','QSO','ordinary'])].sort_values(['sid','observation_time'])
    if not len(f):return [],[]
    sample=f.groupby('role').sid.unique()
    f=f[f.sid.isin(np.concatenate([s[:10] for s in sample]))].reset_index(drop=True)
    m=old.prod.CTX[1][k]
    _,t,c,p,_,_=old.apply(f,m,old.prod.CTX[2])
    y,n,ph=dict(layers(f,k,{},['J']))['J']
    z,w=grid.lookup(f,k)
    sd=f.kind.eq('APO/r').to_numpy()
    shift=np.einsum('nij,nj->ni',p,z)
    proj=f[['ra_deg','dec_deg']].to_numpy()
    proj[:,0]=(proj[:,0]-proj[0,0]+180)%360-180
    proj-=np.median(proj,axis=0)
    proj/=np.maximum(.01,abs(proj).max(0))
    rows=[];fd=[]
    for i in f.groupby('sid').indices.values():
        role=f.role.iloc[i[0]]
        mask=sd[i]
        for label,apply in zip(FOUR,[False,mask,~mask,True]):
            base=y[i]-shift[i]*np.broadcast_to(apply,(len(i),))[:,None]
            fit,_,H=old.trial(t[i],base,c[i],m[0])
            def motion(a,fix=False):
                q=old.fit_vector_motion(a,t[i],c[i],2015.5,frozen_weight=fit.weight if fix else None)
                return old.icrs_motion(*q.coeff,m[0])['pm_icrs_masyr']
            for axis in np.eye(2):
                for mode,amp in enumerate([1,*proj[i].mean(0)]):
                    if role=='QSO':amp=0
                    inj=(p[i]@axis)*((t[i]-2015.5)*5*amp)[:,None]
                    # Galaxies receive zero kick, so every node is unchanged. Same interpolation.
                    y1=y[i]+inj-(y[i]-base)
                    y2=y[i]-inj-(y[i]-base)
                    v=(motion(y1)-motion(y2))/2
                    rows.append((ix,label,int(axis[1]),mode,5*amp,v@axis,v@axis[::-1],role))
            if label in ('J','T') and role=='test':
                comps={'global':-m[3][f.gi0.to_numpy(int)[i],0],
                      'phot':-ph[i,:,0],'refT':-(p[i]@w[i,0,:,None])[...,0],
                      'calibration':-n[i,0],'r':-ph[i,:,1]}
                for tag,d in comps.items():
                    deriv=np.einsum('pni,ni->p',H,d)
                    for h in [.001,.002]:
                        def diff(fix):return abs((motion(base+h*d,fix)-motion(base-h*d,fix))/(2*h)-deriv).max()
                        fd.append((label,tag,h,diff(True),diff(False)))
    return rows,fd

def injection(stage):
    global DATA
    DATA=panel(stage)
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
if __name__=='__main__':injection(sys.argv[1])
