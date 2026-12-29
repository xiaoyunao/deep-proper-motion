"""Seal per-visit maps and supported magnitude responses before any external fit."""
from .train_v225 import *
import pickle
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context

def lookup(g,k):
    keys=grid.LOOKUP[k][0]
    ok=np.ones(len(g),bool)
    for v,_ in grid.corners(g.ra_deg.to_numpy(),g.dec_deg.to_numpy(),g.gi0.to_numpy(int)):
        ok&=keys[np.minimum(np.searchsorted(keys,v),len(keys)-1)]==v
    t=np.zeros((len(g),2));w=np.zeros((len(g),48,2))
    if ok.any():t[ok],w[ok]=grid.lookup(g[ok],k)
    return t,w,ok

def xy(f):
    return xyz(f.ra_deg,f.dec_deg)
def surface(args):
    # Same physical scan, position-only controls. Remove translations explicitly.
    a,b=args
    q=CTRL.iloc[a]
    v=F.iloc[b]
    p=xy(q);r=xy(v)
    cen=p.mean(0);cen/=np.linalg.norm(cen)
    base=np.linalg.svd(p-cen,full_matrices=False)[2][:2].T
    base*=np.where(base[np.argmax(abs(base),0),np.arange(2)]<0,-1,1)
    X=np.degrees((p-cen)@base)
    Z=np.degrees((r-cen)@base)
    w=q.w.to_numpy()
    y=q[['e','n']].to_numpy()
    # Same algorithm on injected and permuted references.
    y=np.column_stack([y,y[np.random.default_rng(225).permutation(len(y))],X*20])
    out=np.zeros((len(r),14))
    out[:,:2]=Z
    tree=cKDTree(p)
    for i,ids in enumerate(tree.query_ball_point(r,2*np.sin(np.deg2rad(.15)))):
        if len(ids)<5:continue
        a=np.asarray(ids)
        h=(X[a]-Z[i])/.30
        W=w[a]*np.maximum(0.,1.-(h*h).sum(1))**2
        if W.sum()<=0:continue
        n=W.sum()**2/(W@W)
        if n<5:continue
        def local(W):
            center=np.average(h,axis=0,weights=W)
            x=h-center
            mat=(x.T*W)@x
            if np.linalg.cond(mat)>1e6:return np.zeros(y.shape[1]),0.
            gain=-center@np.linalg.inv(mat+np.eye(2)/900)@(x.T*W)
            return gain@y[a],np.sqrt(np.sum(gain**2/w[a]))
        delta,se=local(W)
        W[np.argmax(W)]=0
        out[i,2:8]=delta
        out[i,8:10]=local(W)[0][:2]
        out[i,10:]=n,se,X[a,0].min(),X[a,0].max()
    k=out[:,10]>=5
    if k.any():out[k,2:10]-=out[k,2:10].mean(0)
    return b,out

def spatial(g):
    global CTRL,F
    f=g[g.use.eq('ref')].copy()
    f['w']=2/(5000+f.sigma_east_mas**2+f.sigma_north_mas**2)
    for _,z in f.groupby('component'):
        h=subtract(z[['jx','jy']].values,z.sid,z.w.to_numpy())
        f.loc[z.index,['e','n']]=np.linalg.solve(native(z),h[...,None])[...,0]
    CTRL=f[f.kind.eq('APO/r')].copy()
    F=g[g.kind.eq('APO/r')&~g.use.isin(['ref','train'])].copy()
    out=np.zeros((len(F),14))
    ref=CTRL.groupby('group').indices
    tasks=[(ref[k],v) for k,v in F.groupby('group').indices.items() if k in ref and len(ref[k])>=5]
    with ProcessPoolExecutor(min(16,int(os.environ['NCPU'])),mp_context=get_context('fork')) as p:
        for b,result in p.map(surface,tasks):out[b]=result
    return pd.DataFrame(out,index=F.index,columns='along across se sn pe pn ie in de dn neff noise lo hi'.split())

def main():
    g=data()
    print('panel',len(g),flush=True)
    assert digest(D/'models.pkl')==read_summary(D/'public/train.json')['sha']
    models=pickle.loads((D/'models.pkl').read_bytes())
    z=spatial(g)
    print('supported',sum(z.neff>=5),flush=True)
    f=g[~g.use.isin(['ref','train','repeat'])].copy()
    f['fold']=np.where(f.role.eq('QSO'),f.sector,5)
    p=f[['sid','detection_id','use','kind','fold','group','night','r','passes','pointlike','cell','observation_time','magok']].join(z).copy()
    p['early']=f.kind.eq('APO/r')
    for fold,u in f.groupby('fold'):
        for tag,variant,kink in [('m','normal',False),('k','normal',True),('x','strict',False)]:
            p.loc[u.index,[tag+'e',tag+'n'] if tag!='m' else ['me','mn']]=shift(u,models[fold,variant],kink)[0]
    for outside,i in f.groupby(f.split.eq('outside')):
        grid.D=B/('v2.19' if outside else 'v2.17')
        grid.LOOKUP.clear()
        for k,a in i.groupby('component'):
            grid.prepare_lookup(k)
            for sl in np.array_split(a.index,max(1,len(a)//25000)):
                t,w,ok=lookup(f.loc[sl],k)
                p.loc[sl,['te','tn']]=t
                p.loc[sl,'support']=ok
    p['support']=p.support.astype(bool)
    p['wrong_e']=p.groupby('group').te.transform(lambda x:np.roll(x,len(x)//2))
    p['wrong_n']=p.groupby('group').tn.transform(lambda x:np.roll(x,len(x)//2))
    p['applied']=np.hypot(p.me,p.mn)>1e-5
    p['old_gate']=p.magok&p.pointlike&p.kind.isin(['DECam/g','DECam/r','DECam/z'])
    print('signing',len(p),p.support.sum(),p.applied.sum(),flush=True)
    path=D/'pred.parquet'
    write_private(p.reset_index(drop=True),path)
    out=dict(code=digest(Path(__file__)),input=read_summary(D/'public/train.json')['sha'],sha=digest(path),rows=len(p),
        spatial=[len(z),sum(z.neff>=5),z[z.neff>=5].noise.median()],unsupported=(~p.support).sum(),coverage={})
    for (role,fold,band,mag),v in p.groupby(['use','fold','kind',np.floor(p.r*2)/2]):
        u=v[v.applied]
        out['coverage'][str((role,fold,band,mag))]=[v.sid.nunique(),len(v),v.pointlike.sum(),v.old_gate.sum(),u.sid.nunique(),len(u),v.support.sum()]
    save_json(D/'public/predict.json',clean(out))
if __name__=='__main__':main()
