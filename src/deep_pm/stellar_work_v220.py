"""Frozen label, matched robust refits. Run on allocated compute nodes only."""
import sys,os,time,hashlib
from .coordinate_metric import forward_jacobian
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import null_space
from scipy import sparse as sp
from .stellar_lock_v220 import D,B,old,archive,frozen,read_summary,digest,save_json,clean,sign,key
from .stellar_replay_v219 import grid
from .unified_model_v212 import design
from .astrometry import project,years
from .stellar_graph_v214 import kernels

BANDS=['DECam/g','DECam/r','DECam/z']
CORE=np.array([0,4,8])
def load(split):
    assert os.getenv('SLURM_JOB_ID') and digest(B/'v2.12/release.json')==old.BASE
    p=D/'private_lock.parquet'
    assert digest(p)==read_summary(D/'lock.json')['source']
    f=pd.read_parquet(p,filters=[('split','=',split)],use_threads=False)
    assert f.detection_id.is_unique
    for role,g in f.groupby('role'):
        assert sign(g[['physical_id','detection_id']])==read_summary(D/'lock.json')['roles'][split+'/'+role]['hash'][1]
    old.prod.setup(B)
    old.ker.ND=48
    for k in f.component.unique():grid.prepare_lookup(k)
    old.setup_targets(f)
    return f

def native(g):
    return g[['a0','a1','a2','a3']].to_numpy().reshape(-1,2,2) if 'a0' in g else forward_jacobian(g.ra_deg,g.dec_deg,old.prod.CTX[1][g.component.iat[0]][0])
def grouped(v,i):
    z=np.zeros((i.max()+1,)+v.shape[1:])
    np.add.at(z,i,v)
    return z

def partial(g,gaia,mag=False,shuffle=False):
    """Schur complement of common group translations and per-star states, including DR3 prior."""
    model=old.prod.CTX[2];coef=np.array(model['coefficient'])
    if mag:g=g[g.kind.isin(['APO/r']+BANDS)]
    else:g=g[g.kind.isin(BANDS)&g.geom&g.chrom]
    if len(g)<20:return
    g=g.sort_values('sid')
    m=old.prod.CTX[1][g.component.iat[0]]
    P=native(g);inv=np.linalg.inv(P)
    X=design(g,model['terms'])
    Y=g[['jx','jy']].to_numpy()
    if gaia:Y=Y-g[['dxe','dxn']].to_numpy()
    else:Y=Y-g.groupby('sid')[['jx','jy']].transform('mean').to_numpy()
    y=(inv@Y[...,None])[...,0]
    cols=[]
    if mag:
        y+=X[:,:,1:12]@(coef[1:12]*np.isin(np.arange(1,12)%4,[2,3]))
        for band in ['APO/r']+BANDS:
            cols.extend((g.kind.eq(band).to_numpy()[:,None]*g.dm.to_numpy()[:,None]*e for e in np.eye(2)))
    else:
        y+=X[:,:,CORE]@coef[CORE]
        col=g.dc.to_numpy().copy()
        if shuffle:
            rng=np.random.default_rng(220)
            for a in g.groupby('group').indices.values():col[a]=rng.permutation(col[a])
        cols.extend([g.kind.eq(b).to_numpy()[:,None]*col[:,None]*g[['ze','zn']].to_numpy() for b in BANDS])
    n=len(cols)
    for b in (['APO/r'] if mag else [])+BANDS:
        mask=g.kind.eq(b).to_numpy()[:,None]
        for z in [g.dc.to_numpy(),g.fwhm.fillna(0).to_numpy(),(g.ra_deg-g.ra_deg.median()).to_numpy(),(g.dec_deg-g.dec_deg.median()).to_numpy()]+([] if mag else [g.dm.to_numpy()]):
            for e in np.eye(2):cols.append(mask*z[:,None]*e)
    if mag:cols.extend([X[:,:,i] for i in CORE])
    groups,labels=pd.factorize(g.group)
    if len(labels)>500:return
    N=2*len(labels)
    Z=sp.hstack([sp.csr_matrix(np.stack(cols+[y],axis=-1).reshape(len(g)*2,-1)),sp.eye(N,format='csr')[(2*groups[:,None]+np.arange(2)).ravel()]],format='csr')
    v=(2500+g[['sigma_east_mas','sigma_north_mas']].to_numpy()**2).reshape(-1)
    assert np.isfinite(Z.data).all()
    # whitened Gaia state or a free plane line
    a=g[old.GP].to_numpy().reshape(-1,2,5) if gaia else np.concatenate([inv,inv*(years(g.observation_time)-2015.5)[:,None,None]],axis=2)
    p=a.shape[-1]
    i=pd.factorize(g.sid)[0]
    V=sp.csr_matrix((a.ravel(),(np.repeat(np.arange(len(i)*2),p),(np.repeat(i,2)[:,None]*p+np.arange(p)).ravel())),shape=(2*len(g),(i.max()+1)*p))
    W=Z.multiply(1/v[:,None]).tocsr()
    A=grouped(a.transpose(0,2,1)@(a/v.reshape(-1,2,1)),i)
    if gaia:A+=np.eye(p)
    U=V.T@W
    F=(Z.T@W-U.T@kernels.block(np.linalg.pinv(A,hermitian=True))@U).toarray()
    ix=list(range(n))+[len(cols)]
    rest=np.delete(np.arange(len(F)),ix)
    h=F[np.ix_(ix,rest)]
    G=F[np.ix_(ix,ix)]-h@np.linalg.pinv(F[np.ix_(rest,rest)],hermitian=True,rcond=1e-10)@h.T
    return (G+G.T)/2

def train(f):
    out={}
    for mode in ('gaia','blind','repeat','joint','shuffle','mag'):
        rows=[];pop=[]
        for _,g in f.groupby(['origin','component']):
            parts=[]
            for role in (['train','repeat'] if mode=='joint' else ['repeat'] if mode=='repeat' else ['train']):
                t=g[g.role.eq(role)]
                a=partial(t,role=='train' and mode!='blind',mode=='mag',mode=='shuffle')
                if a is not None:parts.append(a);pop.append(t)
            if parts:rows.append(sum(parts))
        if not rows:continue
        v=pd.concat(pop)
        def solve(H):return np.linalg.pinv(H[:-1,:-1],hermitian=True,rcond=1.e-8)@H[:-1,-1]
        H=sum(rows)
        val=solve(H)
        delta=np.array([solve(H-r) for r in rows])
        cov=np.cov(delta.T)*(len(rows)-1)**2/len(rows)
        stats=[]
        for b in (['APO/r'] if mode=='mag' else [])+BANDS:
            g=v[v.kind.eq(b)&v.chrom&v.geom]
            stats.append(dict(b=b,n=g.sid.nunique(),night=g.night.nunique(),v=len(g),groups=g.group.nunique(),
              quantiles=np.percentile(np.c_[g.r,g.obs_gi,g.sec_z,np.arctan2(g.ze,g.zn)],[5,50,95],axis=0) if len(g)>10 else None))
        out[mode]=dict(b=val,cov=cov,support=stats,blocks=len(rows),eig=np.linalg.eigvalsh(H[:-1,:-1]),info=H[:-1,:-1])
    return out

def main():
    action=sys.argv[1]
    if action=='train':
        f=load('dev')
        params=train(f)
        assert set(params)=={'joint','gaia','blind','repeat','shuffle','mag'}
        save_json(D/'train.json',clean(params))
    else:run(action)


def peel(f):
    a=f[f.role.isin(['ref','anchor'])]
    while len(a):
        before=len(a)
        enough=a.groupby('role').group.nunique()
        if len(enough)<2:break
        z=a.groupby(['group','role']).sid.nunique().unstack(fill_value=0)
        a=a[a.group.isin(z[z.min(axis=1)>=5].index)]
        a=a[a.groupby('sid').group.transform('nunique')>=np.where(a.role.eq('anchor'),3,2)]
        if len(a)==before:return a
    return a.iloc[:0]

def system(a,names,mode):
    """Normal matrix after eliminating each source position and optionally velocity."""
    ids=pd.factorize(a.sid)[0]
    groups=names.get_indexer(a.group)
    t=years(a.observation_time)-2015.5
    sd=a.kind.eq('APO/r').to_numpy()
    v=2500+a[['sigma_east_mas','sigma_north_mas']].to_numpy()**2
    j=native(a)
    w=1/((j**2*v[:,None,:]).sum(2).mean(1))
    E=sp.csr_matrix((np.ones(len(a)),(np.arange(len(a)),groups)),shape=(len(a),len(names)))
    def residualize(Y):
        if mode=='prior':return Y
        u=np.column_stack([np.ones(len(a)),t]) if mode=='free' else np.ones((len(a),1))
        A=np.linalg.pinv(grouped(w[:,None,None]*u[:,:,None]*u[:,None,:],ids),hermitian=True)
        beta=A@grouped((w[:,None]*u)[:,:,None]*Y[:,None,:],ids)
        return Y-np.einsum('ij,ijk->ik',u,beta[ids])
    # Use a sparse source Schur matrix for large visit sets.
    H=sp.diags(w)
    if mode!='prior':
        u=np.column_stack([np.ones(len(a)),t]) if mode=='free' else np.ones((len(a),1))
        k=u.shape[1]
        V=sp.csr_matrix((u.ravel(),(np.repeat(np.arange(len(a)),k),(ids[:,None]*k+np.arange(k)).ravel())))
        G=V.T@H@E
        A=grouped(w[:,None,None]*u[:,:,None]*u[:,None,:],ids)
        normal=(E.T@H@E-G.T@kernels.block(np.linalg.pinv(A,hermitian=True))@G).toarray()
    else:normal=(E.T@H@E).toarray()
    def rhs(y):
        return E.T@(w[:,None]*residualize(y.reshape(len(a),-1)))
    return normal,rhs,w,E
def projectors(S,G,t):
    t=t-t.mean()
    if np.ptp(t)<1:raise ValueError('span')
    Q=null_space(np.array([np.ones(len(t)),t]))
    R=Q.T@S@Q
    eig=np.linalg.eigvalsh(R)
    if not len(eig) or eig[0]<=eig[-1]*1e-9 or t@G@t<1e-8:raise ValueError('rank')
    P=Q@np.linalg.solve(R,Q.T)
    drift=np.outer(t,t)/(t@G@t)
    return P,drift,float(eig[-1]/eig[0])

def perturb(coeff,keyname):
    vals=coeff[keyname]
    w,V=np.linalg.eigh(vals['cov'])
    return np.random.default_rng(220+(keyname=='mag')).normal(size=(48,len(w)))@(V*np.sqrt(w.clip(0))).T

def layers(g,k,params,options):
    ctx=old.prod.CTX
    m=ctx[1][k];c0=ctx[-1][k]
    ix=g.gi0.to_numpy(int)
    model=ctx[2]
    X=design(g,model['terms'])
    p=native(g)
    b=np.array(model['coefficient'])
    dr=np.asarray(model['reference_shift'])+model['noise']
    C=g[['cx','cy']].to_numpy()
    raw=C+c0[2][ix]
    assert np.max(abs(raw-project(g.ra_deg,g.dec_deg,c0[0])))<1e-4
    Z=C-(m[2][ix]-c0[2][ix])
    J=g[['jx','jy']].to_numpy()
    assert np.max(abs(Z-(p@X)@b-J))<1e-4
    kmask=g.pointlike.to_numpy()&g.chrom.to_numpy()&g.geom.to_numpy()&g.kind.isin(BANDS).to_numpy()
    # Paired nominal positions and derivatives of subtracted offsets
    mask=np.arange(15)
    point=mask<12
    onlyK=point&(mask%4==0)
    L=point&(mask%4==1)
    M=point&(mask%4>=2)
    mag=g.pointlike.to_numpy()&g.magok.to_numpy()&g.chrom.to_numpy()&g.kind.isin(['APO/r']+BANDS).to_numpy()&g.r.between(17,20.5).to_numpy()

    a=np.zeros((len(g),2,8))
    for idx,q in enumerate(['APO/r']+BANDS):
        ok=mag&g.kind.eq(q).to_numpy()
        a[ok,:,2*idx:2*idx+2]=np.eye(2)
    sd=g.kind.eq('APO/r').to_numpy()
    col=np.sqrt(g.p22.fillna(0).to_numpy())
    err=g.magnitude_error_median.where(g.magok,0).to_numpy()
    dX=[]
    for colname in ['dc','dm']:
        v=g.copy(deep=False)
        v[colname]=v[colname]+1.
        dX.append(design(v,model['terms'])-X)
    for label in options:
        if label in ['raw','C0']:
            yield label,(raw if label=='raw' else C,np.zeros((len(g),48,2)) if label=='raw' else c0[3][ix],np.zeros((len(g),2,2)))
            continue
        use={'gal':~point,'k':~(L|M),'L':~M,'noL':~L,'noK':~onlyK}.get(label,mask>=0)
        cb=b*use; dd=dr*use
        if label in ('joint','blind','gaia','repeat','mix'):
            source='joint' if label=='mix' else label
            vals=params[source]
            sup=np.array([u['n']>=100 and u['night']>=5 for u in vals['support']])
            if min(vals['eig'])<=1.e-8*max(vals['eig']):sup[:]=False
            cb[CORE[sup]]=np.asarray(vals['b'])[sup]
            dd[:,CORE[sup]]=perturb(params,source)[:,sup]
        y=Z-(p@X)@cb
        noise=m[3][ix]+((p@X)@dd.T).transpose(0,2,1)
        photo=p@np.stack([dX[0]@cb*col[:,None],dX[1]@cb*err[:,None]],axis=2)
        if label in ['00','S','N','SN','mix']:
            on=mag & ((sd & ('S' in label))|(~sd & ('N' in label or label=='mix')))
            mat=(p@a)*on[:,None,None]
            change=mat@params['mag']['b']-(p@dX[1])@cb*mag[:,None]
            y-=change*g.dm.to_numpy()[:,None]
            photo[:,:,1]+=change*err[:,None]
            noise+=((mat@perturb(params,'mag').T)*g.dm.to_numpy()[:,None,None]-((p@X[:,:,M])@dd[:,M].T)*mag[:,None,None]).transpose(0,2,1)
        if label=='T':
            z,w=grid.lookup(g,k)
            y-=(p@z[...,None])[...,0]
            noise+=w@p.transpose(0,2,1)
        yield label,(y,noise,photo)

def frame(g,k,params):
    c=peel(g)
    result={};audit=[]
    if len(c)==0:return result,audit
    names=pd.Index(sorted(c.group.unique()))
    # Same connected groups, independent of PM.
    v=c[c.role.eq('anchor')]
    E=sp.csr_matrix((np.ones(len(v)),(pd.factorize(v.sid)[0],names.get_indexer(v.group))))
    count,lab=sp.csgraph.connected_components(E.T@E)
    for u in range(count):
        labels=names[lab==u]
        if not 3<=len(labels)<=550:continue
        x=c[c.group.isin(labels)].copy()
        ref=x[x.role.eq('ref')]
        star=x[x.role.eq('anchor')]
        t=years(x.groupby('group').observation_time.mean().loc[labels])
        t-=t.mean()
        G,gr,gw,ge=system(ref,labels,'galaxy')
        S,sr,sw,se=system(star,labels,'free')
        A,ar,aw,ae=system(star,labels,'prior')
        if np.linalg.matrix_rank(G,tol=max(np.diag(G))*1.e-9)!=len(G)-1:continue
        try:
            P,F,condition=projectors(S,G,t)
            U=projectors(A,G,t)[0]
        except ValueError:continue
        W=np.linalg.pinv(G,hermitian=True,rcond=1.e-9)
        R=np.eye(len(t))-F@G
        def targets(f,d,labels):
            s=native(f)
            sigma=np.sqrt(2500+f[['sigma_east_mas','sigma_north_mas']].to_numpy()**2)
            rng=np.random.default_rng(220+int(key(str(f.physical_id.iloc[0]))[:7],16))
            w=(rng.normal(size=(len(f),48,2))*sigma[:,None,:])@s.transpose(0,2,1)
            codes=pd.factorize(f.sid)[0]
            pr=(s@f[old.GP].to_numpy().reshape(-1,2,5))
            ga=rng.normal(size=(codes.max()+1,5,48))
            for name,(y,N,ph) in layers(f,k,params,labels):
                d[name]=np.concatenate([y[:,None,:],N+w+np.einsum('nip,pnd->ndi',ph,rng_ph(f.sid.to_numpy()))],axis=1)
            return np.concatenate([f[['dxe','dxn']].to_numpy()[:,None,:],(pr@ga[codes]).transpose(0,2,1)],axis=1)
        def rng_ph(i):
            return np.stack([kernels.phot_noise(i,'gi'),kernels.phot_noise(i,'r')])
        ga={};st={}
        targets(ref,ga,['J'])
        truth=targets(star,st,['J','mix','joint','SN'])
        B0=gr(ga['J'])
        def save(n,z):result.setdefault(n,[]).append((labels,z.reshape(len(labels),49,2)))
        save('local',W@B0)
        for lab,val in st.items():
            rel=P@sr(val)
            save({'J':'star','mix':'all','joint':'starK','SN':'starM'}[lab],R@rel+F@B0)
        save('prior',R@U@ar(st['J']-truth)+F@B0)
        # Exact linear response on the actual group graph, plus +/-5 plane velocity.
        tx=years(star.observation_time)-2015.5
        pos=star.groupby('sid').ra_deg.transform('mean').to_numpy()
        grad=(pos-np.median(pos))/max(np.ptp(pos)/2,.001)
        m=5*tx[:,None]*np.c_[np.ones(len(tx)),grad]
        inj=R@P@sr(m)
        bad=R@U@ar(m)
        sig=np.sin(np.arange(len(t))*13)*25
        sig-=np.c_[np.ones(len(t)),t]@np.linalg.lstsq(np.c_[np.ones(len(t)),t],sig,rcond=None)[0]
        recovery=R@P@sr((se@sig)[:,None])+F@gr((ge@sig)[:,None])
        audit.append(dict(groups=len(labels),stars=star.sid.nunique(),galaxies=ref.sid.nunique(),condition=condition,
          max_injected_mas=np.abs(inj).max(0),mismatch_mas=np.abs(bad).max(0),
          group_rms=np.std(sig),group_error=np.std(recovery.ravel()-sig),drift=np.ptp((F@(B0-G@(P@sr(st['J']))))[:,:2],axis=0),
          neff=np.percentile((se.T@sw)**2/(se.T@(sw**2)),[0,50,100])))
    return result,audit

OPTIONS='J raw C0 gal k L noK noL T gaia blind repeat joint 00 S N SN mix'.split()
PARENT={'local':'J','star':'J','prior':'J','starK':'joint','starM':'SN','all':'mix'}
def versions(g,k,params,net):
    for lab,(y,n,p) in layers(g,k,params,OPTIONS):
        yield lab,y,n,p
        for v,b in PARENT.items():
            if b!=lab:continue
            a,h=y.copy(),n.copy()
            for groups,values in net.get(v,[]):
                i=groups.get_indexer(g.group)
                ok=i>=0
                a[ok]-=values[i[ok],0]
                h[ok]+=values[i[ok],1:]
            yield v,a,h,p

def gauge(H,late,t):
    u=np.column_stack([np.ones(len(t)),t-t.mean()])
    residual=late-u@np.linalg.lstsq(u,late,rcond=None)[0]
    H=H.transpose(0,2,1)
    a=H@late
    return max(np.abs(H@(late-d)-a).max() for d in (.5,1.)),residual@residual/len(late)

def piece(task):
    ix,k,indices=task
    cache=D/('private_'+SIG+'_%03d'%ix)
    cache.mkdir(exist_ok=True)
    fn=cache/'done.json'
    if fn.exists():
        z=read_summary(fn)
        if all(digest(cache/v)==u for v,u in z['sha'].items()):return z
    f=DATA.iloc[indices]
    net,audit=frame(f,k,PARAMS)
    g=f[~f.role.isin(['ref','anchor','train','repeat'])].sort_values(['sid','observation_time']).reset_index(drop=True)
    assert len(g)
    m=old.prod.CTX[1][k]
    base,t,c,j,_,_=old.apply(g,m,old.prod.CTX[2])
    inv=np.linalg.inv(j)
    prior=j@g[old.GP].to_numpy().reshape(-1,2,5)
    truth=g[['dxe','dxn']].to_numpy()
    src=g.drop_duplicates('sid')
    a=src['sid physical_id origin stage role pointlike obs_gi r refmag error_e error_n ra_deg dec_deg historic'.split()].copy()
    a=a.rename(columns={'ra_deg':'ra','dec_deg':'dec'})
    idx=np.r_[a.index,len(g)]
    night=g.night.to_numpy()
    sd=g.kind.eq('APO/r').to_numpy()
    runs=g.group.str.rsplit(':',n=1).str[0].to_numpy()
    kb=g.kind.isin(BANDS)&g.pointlike&g.chrom&g.geom
    mb=g.r.between(17,20.5)&g.magok&g.chrom&g.pointlike&(g.kind.isin(BANDS)|sd)
    rb=g.group.isin([v for names,_ in net.get('star',[]) for v in names])
    for name,mask in [('K',kb),('M',mb),('R',rb),('Msd',mb&sd),('Mns',mb&~sd)]:
        a[name]=np.add.reduceat(mask.to_numpy().astype(int),idx[:-1])
    a['strict']=(a[['K','Msd','Mns','R']]>0).all(axis=1)
    common=g.role.eq('test') & g.kind.isin(['APO/r']+BANDS)&g.geom&g.chrom&g.magok
    v=g.loc[common,'sid group kind dc dm ze zn fwhm ra_deg dec_deg night'.split()].copy()
    v['origin']=g.origin.iat[0]
    v['role']='test'
    data=a.reset_index(drop=True)
    for tag,mask in [('sd',sd),('ns',~sd)]:
        pos=inv@(old.prod.CTX[-1][k][2][g.gi0.to_numpy(int)])[...,None]
        data[tag+'shift']=pd.Series(np.linalg.norm(pos[:,:,0],axis=1)[mask]).groupby(g.sid[mask].to_numpy()).mean().to_numpy()
    data['visits']=np.diff(idx)
    rows=[];JH=[];meta=[]
    truepm=g[['mue','mun']].to_numpy()
    arrays={}
    data['point']=src.pointlike.to_numpy()
    data['ncam']=g.groupby('sid').kind.nunique().to_numpy()
    data['cam']=g.kind.where(~sd).groupby(g.sid).first().str.split('/').str[0].to_numpy()
    data['earlygroups']=g[sd].groupby('sid').group.nunique().to_numpy()
    data['allruns']=g[sd].groupby('sid').group.apply(lambda l:','.join(sorted(set(q.rsplit(':',1)[0] for q in l)))).to_numpy()
    data['allnights']=g[~sd].groupby('sid').night.apply(lambda l:','.join(sorted(set(map(str,l))))).to_numpy()
    data['Kgal']=np.add.reduceat((~g.pointlike&g.kind.isin(BANDS)&g.geom&g.chrom).to_numpy(int),idx[:-1])
    data['L']=np.add.reduceat((g.pointlike&g.kind.isin(BANDS)&g.chrom).to_numpy(int),idx[:-1])
    data['JM']=np.add.reduceat((g.pointlike&g.kind.isin(BANDS)&g.magok).to_numpy(int),idx[:-1])
    gt=g[['je','jn']].to_numpy()
    ext=g[['other_e','other_n']].to_numpy()
    err=g[['error_e','error_n']].to_numpy()
    roles=g.role.to_numpy()
    keys=pd.util.hash_pandas_object(a.physical_id,index=False).to_numpy()
    yd=g[['jx','jy']].to_numpy()
    for lab,y,n,p in versions(g,k,PARAMS,net):
        assert np.isfinite(y).all() and np.isfinite(n).all() and np.isfinite(p).all(),lab
        v[[lab+'e',lab+'n']]=(inv[common]@(y[common]-truth[common])[...,None])[...,0]
        rec=[];syn=[]
        for h,(l,u) in enumerate(zip(idx,idx[1:])):
            s=slice(l,u)
            role=roles[l]
            early=sd[s]
            assert early.any() and (~early).any()
            fit,pm,H=old.trial(t[s],y[s],c[s],m[0],truth[s] if role=='test' else None)
            draws=np.einsum('pni,ndi->dp',H,n[s])
            phot=np.einsum('pni,nij->pj',H,p[s])
            V=np.einsum('pni,nij,qnj->pq',H,c[s]/fit.weight[:,None,None],H)+np.cov(draws.T)+phot@phot.T
            if role=='test':
                z=np.einsum('pni,nij->pj',H,prior[s])
                V+=z@z.T
            if lab=='J':
                JH.append((pm.copy(),H,fit.weight))
                diff=np.linalg.norm(pm-gt[l])/max(1.,np.linalg.norm(pm)) if role not in ('test','held') else np.nan
                gauge_err,info=gauge(H,(~early).astype(float),t[s])
                meta.append((runs[l],night[u-1],len(set(runs[s][early])),len(set(night[s][~early])),np.ptp(t[s]),diff,gauge_err,info))
            jpm,hh,ww=JH[h]
            pred=pm-jpm-np.einsum('pni,ni->p',hh,y[s]-yd[s])
            if role in ('GPS1+','HLC'):
                pm=pm-ext[l]
                V+=np.diag(err[l]**2)
            hold=[]
            for early_mode in (False,True):
                pred0=archive.predict(t[s],y[s],c[s],j[s],n[s],p[s],early,night[s],runs[s],int(keys[h]),early_mode)
                hold.append(np.hypot(pred0['Te'],pred0['Tn']) if pred0 else np.nan)
            direct=(old.icrs_motion(*fit.coeff,m[0])['pm_icrs_masyr']-truepm[l]) if role=='test' else np.full(2,np.nan)
            syn.append(-draws)
            rec.append((*direct,*pm,V[0,0],V[0,1],V[1,1],np.linalg.norm(pred),np.max(abs(fit.weight-ww)),*hold))
        arrays[lab]=np.array(syn,np.float32)
        rows.append(pd.DataFrame(rec,columns='de dn e n ve ven vn reweight wdiff hn hs'.split()).assign(label=lab,sid=data.sid))
    data['early late runs nights span jerr gauge info'.split()]=pd.DataFrame(meta)
    table=pd.concat(rows,ignore_index=True)
    assert np.isfinite(table[['e','n']]).all().all()
    np.savez(cache/'syn.npz',**arrays)
    files={'syn.npz':digest(cache/'syn.npz')}
    for name,df in [('positions',v),('pm',table),('src',data)]:
        df.to_parquet(cache/name,index=False)
        files[name]=digest(cache/name)
    note=clean(dict(sha=files,n=len(a),visits=len(g),frames=audit,jerror=data.jerr.max(),gauge=data.gauge.max(),strict=data.strict.sum(),positions=len(v)))
    save_json(fn,note)
    print(ix,len(a),len(audit),note['jerror'],flush=True)
    return note

def run(action):
    global DATA,PARAMS,SIG
    assert action in ['dev','eval']
    DATA=load(action)
    PARAMS=read_summary(D/'train.json')
    terms=old.prod.CTX[2]['terms']
    print(terms)
    assert terms[:12]==[[b,q,'point'] for b in BANDS for q in ['dcr','ce','me','mn']]
    SIG=action+key(digest(D/'private_lock.parquet')+digest(D/'train.json')+digest(Path(__file__)))[:12]
    chunks=[(i,k,v) for i,((o,k),v) in enumerate(DATA.groupby(['origin','component']).indices.items())]
    with old.ProcessPoolExecutor(max_workers=min(14,int(os.environ['SLURM_CPUS_PER_TASK'])//2),mp_context=old.get_context('fork')) as ex:
        done=list(ex.map(piece,chunks))
    out=dict(signature=SIG,blocks=len(done),jerror=max(x['jerror'] or 0 for x in done),gauge=max(x['gauge'] for x in done),
             frames=[u for x in done for u in x['frames']],**{q:sum(x[q] for x in done) for q in ['n','strict','visits','positions']})
    save_json(D/(action+'.json'),clean(out))
if __name__=='__main__':main()
