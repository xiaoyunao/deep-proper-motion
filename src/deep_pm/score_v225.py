"""Frozen-coordinate refits; no use of validation truth for parameter choice."""
from .predict_v225 import *
import hashlib
FOUR=['A','B','C','D']
BASE=FOUR+' late T hinge ion ioff S strict wrong'.split()
HIST='raw C0 net pointK L offK offL offM noNet noNetK noNetM brightS brightN brightBoth'.split()
def vec(a,x):
    return np.einsum('nij,nj->ni',a,x)
def more(g):
    return g.use.isin(['cluster','validate','development','gaia','GPS1+','HLC','held','ordinary','history'])
def run_piece(z):
    name,idx=z
    out=D/'fit'/name
    receipt=out.with_suffix('.json')
    if receipt.exists():
        stamp=read_summary(receipt)
        if all(digest(out.with_suffix('.'+n))==v for n,v in stamp.items()):return stamp
    g=F.iloc[idx].copy().reset_index(drop=True)
    p=P.iloc[idx].reset_index(drop=True)
    k=g.component.iat[0]
    grid.D=B/('v2.19' if g.split.iat[0]=='outside' else 'v2.17')
    grid.LOOKUP.clear()
    grid.prepare_lookup(k)
    t10,noise,ok=lookup(g,k)
    assert np.array_equal(ok,p.support) and np.allclose(t10,p[['te','tn']])
    m=old.prod.CTX[1][k]
    model=old.prod.CTX[2]
    c0=old.prod.CTX[-1][k]
    _,t,c,j,_,_=old.apply(g,m,model)
    prior=j@g[old.GP].to_numpy().reshape(-1,2,5)
    q=dict(layers(g,k,PARAM,['J','S','SN']))
    y,n,ph=q['J']
    np.testing.assert_allclose(y,g[['jx','jy']],rtol=0,atol=1.e-4)
    y=g[['jx','jy']].to_numpy()
    ix=g.gi0.to_numpy(int)
    b=np.array(model['coefficient'])
    X=j@design(g,model['terms'])
    K,L,M=[X[:,:,a]@b[a] for a in [[0,4,8],[1,5,9],[2,3,6,7,10,11]]]
    a=g[['cx','cy']].to_numpy()
    net=m[2][ix]-c0[2][ix]
    shifts=np.zeros_like(y);der=shifts.copy();md=n.copy()*0
    for r,l in p.groupby('fold').indices.items():
        shifts[l],der[l],md[l]=shift(g.iloc[l],MODEL[r,'normal'],draw=True)
    assert np.allclose(shifts,p[['me','mn']])
    md=md@j.transpose(0,2,1)
    noise=noise@j.transpose(0,2,1)
    deriv=vec(j,der)*g.magnitude_error_median.fillna(0).to_numpy()[:,None]
    dm=vec(j,shifts)
    sd=p.early.values
    early=vec(j,t10)*sd[:,None]
    late=vec(j,t10)*(~sd[:,None])
    i=g.kind.eq('DECam/i').values[:,None]
    def xy2(s):return vec(j,p[s].fillna(0).to_numpy())
    dh=q['S'][0]-q['J'][0];dl=q['SN'][0]-q['S'][0]
    dy=dict(A=np.zeros_like(y),B=-dm,C=-early,D=-early-dm,late=-late,T=-late-early,
        hinge=-xy2(['ke','kn']),ion=-dm*i,ioff=-dm*(~i),S=-early-xy2(['se','sn']),
        strict=-xy2(['xe','xn']),wrong=-xy2(['wrong_e','wrong_n'])*sd[:,None],
        raw=a+c0[2][ix]-y,C0=a-y,net=a-net-y,pointK=a-net-K-y,L=a-net-K-L-y,
        offK=K,offL=L,offM=M,noNet=net,noNetK=net+K,noNetM=net+M,
        brightS=dh,brightN=dl,brightBoth=dh+dl)
    inv=np.linalg.inv(j)
    V=g[['sid','kind','group','night','r','obs_gi','fwhm','shape','pointlike','magok','use','detection_id','sector','cell','ra_deg','dec_deg']].copy()
    V['time']=t
    V['sd']=sd
    V['applied']=p.applied
    V['jm']=np.linalg.norm(M,axis=1)>1.e-5
    V['along']=p.along
    V['across']=p.across
    V['neff']=p.neff
    V['se_noise']=p.noise
    V['dmax']=np.hypot(p.se-p.de,p.sn-p.dn)
    V['geometry']=np.hypot(g.ze,g.zn)
    V[['te','tn']]=t10
    V[['se','sn']]=p[['se','sn']]
    V[['injE','injN']]=p[['ie','in']]
    V[['me','mn']]=shifts
    starts=np.r_[np.flatnonzero(~g.sid.duplicated()),len(g)]
    R=g.iloc[starts[:-1]][['physical_id','sid','role','use','origin','split','r','obs_gi','sector','cell','pointlike','passes','je','jn','ra_deg','dec_deg','mode']].reset_index(drop=True)
    gt=g[['dxe','dxn']].to_numpy()
    ext=g[['other_e','other_n']].to_numpy()
    err=g[['error_e','error_n']].to_numpy()
    role=g.use.values
    results=[]
    draws=[]
    h=np.empty((len(g),4))
    residual=np.empty_like(y)
    for l,u in zip(starts[:-1],starts[1:]):
        s=slice(l,u)
        truth=gt[s] if role[l]=='gaia' else None
        external=role[l] in ('GPS1+','HLC')
        cl=role[l]=='cluster'
        rec={}
        sync=[]
        cand=BASE+HIST if role[l] in ('validate','history','development','cluster','gaia') else BASE
        inj=cl or truth is not None
        extra={}
        if inj:
            grad=(g.ra_deg.iat[l]%1-.5)*8
            for label,x in [('plus',[5,5]),('minus',[-5,-5]),('gradient',[grad,-grad])]:
                extra[label]=vec(j[s],(t[s]-2015.5)[:,None]*x)+dy['D'][s]
            if cl:
                for label,x in [('early10',[10,10]),('early16',[0,16]),('earlyMinus',[0,-16])]:
                    extra[label]=vec(j[s],sd[s,None]*np.array(x))
        for lab in cand+list(extra):
            delta=extra[lab] if lab in extra else dy[lab][s]
            if lab!='A' and not np.any(delta):
                fit,pm,H=f0,pm0,H0
            else:fit,pm,H=old.trial(t[s],y[s]+delta,c[s],m[0],truth)
            if lab=='A':
                f0,pm0,H0=fit,pm,H
                h[s]=(H.transpose(1,0,2)@j[s]).reshape(-1,4)
                base=y[s] if truth is None else y[s]-truth
                residual[s]=vec(inv[s],base-np.average(base,axis=0,weights=fit.weight))
            rec[lab+'E'],rec[lab+'N']=pm-ext[l] if external else pm
            if lab in FOUR or lab in HIST:
                fix=np.einsum('pni,ni->p',H0,delta)
                rec[lab+'fixedE'],rec[lab+'fixedN']=fix
                rec[lab+'weight']=np.max(abs(fit.weight-f0.weight))
            if lab in FOUR:
                common=n[s].copy()
                photo=ph[s].copy()
                if lab in ('C','D'):common+=noise[s]*sd[s,None,None]
                if lab in ('B','D'):
                    common+=md[s]
                    photo[:,:,1]+=deriv[s]
                d=np.einsum('pni,ndi->dp',H,common)
                sync.append(d)
                photo=np.einsum('pni,nij->pj',H,photo)
                U=np.einsum('pni,nij,qnj->pq',H,c[s]/fit.weight[:,None,None],H)+photo@photo.T
                if truth is not None:
                    a5=np.einsum('pni,nij->pj',H,prior[s])
                    U+=a5@a5.T
                if external:U+=np.diag(err[l]**2)
                cov=U+np.cov(d.T)
                rec[lab+'ve'],rec[lab+'vn']=np.diag(cov)
                rec[lab+'en']=cov[0,1]
                rec[lab+'ue'],rec[lab+'un']=np.diag(U)
        results.append(rec)
        draws.append(sync)
    R=pd.concat([R,pd.DataFrame(results)],axis=1)
    V[['hee','hen','hne','hnn']]=h
    V[['re','rn']]=residual
    assert np.isfinite(R[['AE','AN','DE','DN']].values).all()
    R.to_parquet(out.with_suffix('.pm'),index=False)
    V.to_parquet(out.with_suffix('.vis'),index=False)
    np.save(out.with_suffix('.npy'),np.array(draws))
    stamp={n:digest(out.with_suffix('.'+n)) for n in ['pm','vis','npy']}
    save_json(receipt,stamp)
    return stamp

def init():
    global F,P,MODEL,PARAM
    path=D/'pred.parquet'
    assert digest(path)==read_summary(D/'public/predict.json')['sha']
    assert digest(D/'models.pkl')==read_summary(D/'public/train.json')['sha']
    MODEL=pickle.loads((D/'models.pkl').read_bytes())
    PARAM=read_summary(B/'v2.20/train.json')
    f=data()
    F=f[more(f)].reset_index(drop=True)
    P=pd.read_parquet(path)
    P=P[P.use.isin(F.use.unique())].reset_index(drop=True)
    assert np.array_equal(F.detection_id,P.detection_id)
    assert np.array_equal(F.sid,P.sid) and np.array_equal(F.group,P.group)
    assert F.detection_id.is_unique
def tasks():
    sig=hashlib.sha256((digest(Path(__file__))+digest(D/'pred.parquet')).encode()).hexdigest()[:12]
    work=[]
    for _,v in F.groupby(['component',F.split.eq('outside')]):
        for _,t in v.groupby(v.sid.ne(v.sid.shift()).cumsum()//320):
            work.append((sig+'_%04d'%len(work),t.index.to_numpy()))
    return work
def main():
    init()
    work=tasks()
    print('work',len(work),len(F),F.sid.nunique(),F.use.unique(),flush=True)
    (D/'fit').mkdir(exist_ok=True)
    out={}
    with ProcessPoolExecutor(int(os.environ['NCPU'])-2,mp_context=get_context('fork')) as pool:
        for i,(q,s) in enumerate(zip(work,pool.map(run_piece,work))):
            out[q[0]]=s
            if i%20==0:print('verified',i,flush=True)
    save_json(D/'fits.json',out)
    save_json(D/'public/score.json',dict(code=digest(Path(__file__)),pred=digest(D/'pred.parquet'),fits=digest(D/'fits.json'),n=F.sid.nunique(),visits=len(F),parts=len(work)))
if __name__=='__main__':main()
