"""Common-group local Schur solutions. Offset units are the C0 plane mas."""
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.sparse.csgraph import connected_components
from .stellar_model_v213 import (B,W,ID,GP,os,GPATH,PROX,read_summary,digest,save_json,clean,
    xy,jac,local,proxy,matrix,sums,load,ProcessPoolExecutor,get_context)
ND=24

def factors(f,s):
    c=proxy(f,s['colour'])
    m=f.mag.to_numpy(float)
    z=f[['ze','zn']].to_numpy()
    ok=(c>=s['domain'][0])&(c<=s['domain'][1])
    mok=(m>=s['m_domain'][0])&(m<=s['m_domain'][1])
    good=np.isfinite(z).all(1)&ok
    def terms(c,m):
        x=matrix(c,m,z,s)
        if s['population']=='point':
            x[~mok,:,-2:]=0
            x[~ok,:,-4:-2]=0
            x[~good,:,:-4]=0
        else:x[~good]=0
        return x*np.asarray(s['use'])[None,None,:]
    X=terms(c,m)
    b=np.asarray(s['coef'])
    dc=((terms(c+1e-4,m)-X)@b)/1e-4
    dm=((terms(c,m+1e-4)-X)@b)/1e-4
    return X,dc,dm

def component(g,model,draw=False):
    """Shared per-band magnitude noise, shared global coefficients for each draw."""
    j=jac(g)
    direct=np.zeros((len(g),3,2))
    e=np.zeros((len(g),ND,2)) if draw else None
    use=np.zeros((len(g),3),bool)
    for (k,p),i in g.groupby(['kind','prole']).indices.items():
        s=model.get(k,{}).get(p)
        if not s or not any(s['use']):continue
        f=g.iloc[i]
        X,dc,dm=factors(f,s)
        b=np.asarray(s['coef'])
        x=j[i]@X
        for col,scope in enumerate([slice(None,-4),slice(-4,-2),slice(-2,None)] if p=='point' else [slice(None)]):
            direct[i,col]=x[:,:,scope]@b[scope]
            use[i,col]=(np.abs(x[:,:,scope]).sum((1,2))>0)
        if draw:
            # Shared random numbers preserve band overlap and source colour across visits.
            rng=np.random.default_rng(213+2*list(PROX).index(k)+(p=='point'))
            v=rng.multivariate_normal(np.zeros(len(b)),s['cov'],size=ND)
            e[i]=(x@v.T).transpose(0,2,1)
            for band in sorted(set(s['colour']+k.split('/')[1:][0].replace('VR',''))|{k.split('/')[1]}):
                d=dc*((band==s['colour'][0])-(band==s['colour'][1]))+dm*(band==k.split('/')[1])
                w=(j[i]@d[:,:,None])[:,:,0]*np.sqrt(f['v'+band].fillna(0).to_numpy())[:,None]
                if not np.any(w):continue
                code,src=pd.factorize(f.sid)
                noise=phot_noise(src.to_numpy(),k.split('/')[0]+band)
                e[i]+=w[:,None,:]*noise[code,:,None]
    return direct,use,e

def phot_noise(sids,band):
    from scipy.special import ndtri
    import hashlib
    seed=int(hashlib.sha256(band.encode()).hexdigest()[:16],16)
    a=np.asarray(sids,np.uint64)[:,None]*np.uint64(0x9E3779B97F4A7C15)+np.arange(ND,dtype=np.uint64)+np.uint64(seed)
    a=(a^(a>>30))*np.uint64(0xBF58476D1CE4E5B9)
    a=(a^(a>>27))*np.uint64(0x94D049BB133111EB)
    return ndtri(((a^(a>>31))>>12).astype(float)*2**-52+2**-53)

def eligible(ref,anchor,minimum=5):
    ga=set(anchor.groupby('group').sid.nunique().loc[lambda v:v>=minimum].index)
    def peel(groups):
        v=ref[ref.group.isin(groups)]
        while len(v):
            a=v[v.groupby('sid').group.transform('nunique')>=2]
            b=a[a.groupby('group').sid.transform('nunique')>=minimum]
            if len(b)==len(v):break
            v=b
        return v
    gr=peel(set(ref.group))
    return ga,set(gr.group),peel(ga)

def block(x):
    n,a,b=x.shape
    return sp.bsr_matrix((x,np.arange(n),np.arange(n+1)),shape=(n*a,n*b)).tocsr()

def solve(f,names,idx,mode,model,draws=True,*,extra=None,prior=False,matrix_free=None,resume=None,fixed_updates=None):
    """Eliminate galaxy positions and Gaussian latent Gaia parameters before group solve."""
    j=jac(f)
    w0=np.linalg.inv(j@((np.eye(2)[None,:,:])*(2500+f[['sigma_east_mas','sigma_north_mas']].to_numpy()[:,None,:]**2))@j.transpose(0,2,1))
    corr,_,noise=component(f,model,draws)
    if extra is not None:extra(f,corr,noise)
    y=xy(f)-corr.sum(1)
    ga=f['sample'].eq('anchor').to_numpy()
    y[ga]-=f.loc[ga,['dxe','dxn']].to_numpy()
    y[~ga]-=f.loc[~ga].groupby('sid')[['cx','cy']].transform('first').to_numpy()
    splits=[]
    for flag in [False,True]:
        ii=np.where(ga==flag)[0]
        if not len(ii):continue
        sid,sources=pd.factorize(f.sid.to_numpy()[ii])
        d=5 if flag else 2
        U=j[ii]@f.iloc[ii][GP].to_numpy().reshape(-1,2,5) if flag else np.tile(np.eye(2),(len(ii),1,1))
        splits.append((flag,ii,sid,len(sources),U,d))
    ng=len(names)
    frozen=np.array([],int)
    if mode=='G':
        a=sp.coo_matrix((np.ones(len(f)),(idx,pd.factorize(f.sid)[0])),shape=(ng,f.sid.nunique())).tocsr()
        nc,labels=connected_components(a@a.T,directed=False)
        frozen=np.asarray([np.argmax(np.bincount(idx)*(labels==j)) for j in range(nc)])
    free=np.setdiff1d(np.arange(2*ng),(2*frozen[:,None]+np.arange(2)).ravel())
    weight=np.ones(len(f))
    def mv(A,b):return (A@b[...,None])[...,0]
    def step(weight):
        w=w0*weight[:,None,None]
        N=block(sums(idx,w))
        rhs=sums(idx,mv(w,y)).reshape(-1)
        blocks=[]
        for flag,ii,sid,ns,U,d in splits:
            h=w[ii]@U
            R=sums(sid,U.transpose(0,2,1)@h)+int(flag)*np.eye(d)
            inv=np.linalg.inv(R)
            t=sums(sid,mv(h.transpose(0,2,1),y[ii]))
            row=2*idx[ii,None,None]+np.arange(2)[None,:,None]
            col=d*sid[:,None,None]+np.arange(d)
            r,c=np.broadcast_arrays(row,col)
            H=sp.coo_matrix((h.ravel(),(r.ravel(),c.ravel())),shape=(ng*2,ns*d)).tocsr()
            T=H@block(inv)
            if matrix_free is None:N-=T@H.T
            rhs-=T@t.ravel()
            blocks.append((ii,sid,U,inv,t,H,T,h))
        if matrix_free is None:
            lu=splu(N.tocsc()[free,:][:,free])
            def apply(b):
                x=np.zeros_like(b)
                x[free]=lu.solve(b[free])
                return x
        else:
            from .stellar_cg_v214 import factor
            apply=factor(N,blocks,free,matrix_free)
        offsets=apply(rhs)
        r=y-offsets.reshape(-1,2)[idx]
        for ii,sid,U,inv,t,H,T,h in blocks:
            u=mv(inv,t-(H.T@offsets).reshape(t.shape))
            r[ii]-=mv(U,u[sid])
        return offsets.reshape(-1,2),r,blocks,apply
    limit=215 if resume is not None else 65
    if fixed_updates is not None:
        assert fixed_updates>=1 and resume is None
        limit=fixed_updates+1
    start=0
    if resume is not None:
        p,sign=resume
        if p.exists():
            with np.load(p,allow_pickle=False) as snapshot:
                assert snapshot['signature'].tolist()==sign
                start=int(snapshot['step'])
                old=snapshot['offsets']
                weight=snapshot['weight']
                assert len(weight)==len(f) and np.isfinite(weight).all() and np.all(weight>0)
    for it in range(start,limit):
        offsets,r,blocks,apply=step(weight)
        if hasattr(extra,"step"):extra.step(it,offsets,r,w0,weight)
        if it:
            peak=abs(offsets-old).max(1)
            change=peak.max()
        if matrix_free is not None and it%5==0:print('iter',mode,it,len(f),change if it else None,flush=True)
        if fixed_updates is None and it and change<.015:break
        old=offsets
        if it==limit-1:break
        weight=np.minimum(1,6/(4+np.einsum('ni,nij,nj->n',r,w0,r)))
        if resume is not None and (it+1)%5==0:
            part=p.with_suffix('.part')
            with part.open('wb') as stream:
                np.savez(stream,signature=sign,step=it+1,offsets=old,weight=weight)
            part.replace(p)
    # Freeze the final IRLS operator for correlated coefficient/photometric perturbations
    # and the per-reference multiplier sandwich. Re-solve each group synchronously.
    delta=np.zeros((ng,ND,2))
    if draws:
        rhs=np.zeros((ng*2,ND))
        for ii,sid,U,inv,t,H,T,h in blocks:
            eta=phot_noise(f.sid.to_numpy()[ii],'ref')
            dy=r[ii,:,None]*eta[:,None,:]-noise[ii].transpose(0,2,1)
            if prior and U.shape[2]==5:
                # Whitened five-parameter Gaia error is shared by all epochs.
                keys=pd.unique(f.sid.to_numpy()[ii])
                z=np.stack([phot_noise(keys,'gaia'+str(k)) for k in range(5)],axis=1)
                dy-=U@z[sid]
            # A class can have no measurements in the final groups of the union.
            # bincount already zero-fills internal gaps. Leave trailing rows at zero.
            contribution=sums(idx[ii],w0[ii]@dy*weight[ii,None,None]).reshape(-1,ND)
            rhs[:len(contribution)]+=contribution
            rhs-=T@sums(sid,h.transpose(0,2,1)@dy).reshape(-1,ND)
        delta=apply(rhs).reshape(ng,2,ND).transpose(0,2,1)
    if fixed_updates is not None and extra is not None:extra.last_update=peak
    if extra is not None:
        extra.finish(f,idx,w0,weight,blocks,apply,r)
    assert np.isfinite(offsets).all()
    return offsets,delta,dict(groups=ng,sources=f.sid.nunique(),visits=len(f),iterations=it+1,
          final_step_mas=change,last_steps=np.percentile(peak,[50,95,99,100]),unresolved=int((peak>.1).sum()),components=len(frozen) if mode=='G' else None,
          group_se=np.percentile(delta.std(1),[16,50,84],axis=0))

def solve_set(label):
    f=FIT.loc[FIT.conn.eq(label)].reset_index(drop=True)
    names=pd.Index(sorted(f.group.unique()))
    path=W/'refined'/f'{label}.parquet'
    note=path.with_suffix('.json')
    if note.exists():
        info=read_summary(note)
        assert info['model']==SIGN and info['sha']==digest(path)
        return
    out=pd.DataFrame(index=names)
    info=dict(model=SIGN,groups=len(names))
    for mode in 'GAH':
        use=f if mode=='H' else f[f['sample'].eq('anchor' if mode=='A' else 'ref')]
        a,d,meta=solve(use,names,names.get_indexer(use.group),mode,MODEL)
        info[mode]=meta
        out[[mode+'x',mode+'y']]=a
        out[mode+'draw']=list(d.reshape(len(a),-1))
        if mode!='H':
            out[mode+'count']=use.groupby('group').sid.nunique()
    out['conn']=f.groupby('group').gconn.first()
    out['component']=f.component.iloc[0]
    out.to_parquet(path)
    save_json(note,clean(dict(info,sha=digest(path))))
    print('graph',label,len(names),len(f),flush=True)

def run():
    global FIT,MODEL,SIGN
    p=W/'model.json'
    cfg=read_summary(p)
    assert cfg['data']==digest(GPATH) and cfg['protocol']==digest(Path('docs/protocol_v213.md'))
    MODEL=cfg['terms']
    SIGN=digest(p)+digest(Path(__file__))
    f=pd.read_parquet(GPATH,filters=[('sample','in',['ref','anchor'])])
    anchor=f[f['sample'].eq('anchor')]
    ref=f[f['sample'].eq('ref')]
    a,g,v=eligible(ref,anchor)
    names=pd.Index(v.group.unique())
    print('groups',len(a),len(g),len(names),flush=True)
    FIT=pd.concat([v,anchor[anchor.group.isin(names)]],ignore_index=True)
    s=pd.factorize(v.sid)[0]
    i=names.get_indexer(v.group)
    first=np.zeros(s.max()+1,int)
    first[s]=i
    edges=sp.coo_matrix((np.ones(len(v)),(i,first[s])),shape=(len(names),len(names)))
    nc,labels=connected_components(edges,directed=False)
    FIT['conn']=FIT.group.map(dict(zip(names,labels)))
    FIT['gconn']=FIT.conn
    s=pd.factorize(FIT.sid)[0]
    i=names.get_indexer(FIT.group)
    first=np.zeros(s.max()+1,int)
    first[s]=i
    edges=sp.coo_matrix((np.ones(len(FIT)),(i,first[s])),shape=(len(names),len(names)))
    nc,labels=connected_components(edges,directed=False)
    FIT['conn']=FIT.group.map(dict(zip(names,labels)))
    count=FIT.groupby('conn').size().sort_values(ascending=False)
    print('refined',nc,count.head().to_list(),'sizes',np.sort(np.bincount(labels))[-10:],flush=True)
    del f,anchor,ref,v
    (W/'refined').mkdir(exist_ok=True)
    # No reference source in two components. Gaia priors can connect disjoint
    # galaxy graphs: explicitly group those graphs for the absolute solves.
    assert FIT.groupby('sid').conn.nunique().max()==1
    with ProcessPoolExecutor(12,mp_context=get_context('fork')) as pool:
        list(pool.map(solve_set,count.index))
    z=pd.concat([pd.read_parquet(W/'refined'/f'{k}.parquet') for k in count.index])
    assert z.index.is_unique and len(z)==len(names)
    # Only one translation per parent tangent plane; graph null modes have no PM information.
    for col in ['x','y']:
        z['G'+col]+=(z['A'+col]-z['G'+col]).groupby(z.component).transform('median')
    z.to_parquet(W/'private_refined.parquet')
    save_json(W/'refined.json',clean(dict(model=digest(p),sha=digest(W/'private_refined.parquet'),
       graph=SIGN,groups=dict(G=len(g),A=len(a),both=len(z),union=len(a|g)),components=nc,
       stats=[read_summary(W/'refined'/f'{k}.json') for k in count.index],
       density=z[['Gcount','Acount']].quantile([.1,.5,.9]).to_dict())))
if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run()
