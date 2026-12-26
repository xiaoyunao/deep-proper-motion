"""Conditional PM budgets and independent, leave-whole-night-out noise diagnostics."""
import numpy as np
import pandas as pd

# Symmetric 2x2 terms stored as (EE,EN,NN), no conditioning on validation PM.
TERMS=('sdss','nsc','floor','ref','coef','cross','photo','gaia')
SUPPORT=('visits','nights','span','max_night','min_w','mean_w')
NOISE=('kind','night_count','e','n','raw_e','raw_n','unit_e','unit_n','common_e','common_n')
BANDS=['APO/r','DECam/u','DECam/g','DECam/r','DECam/i','DECam/z','DECam/Y',
       'DECam/VR','90Prime/g','90Prime/r','Mosaic3/z','other']

def _leave(g,t,f,j,s2,night,kind,refdraw,dev,photo):
    """Delete every visit on the selected night. Work on full-fit residuals:
    the linear contrast annihilates any line, including the fitted one."""
    blank=np.full(len(NOISE),np.nan)
    sid=int(g['sid'][0])
    h=((sid*0x9e3779b97f4a7c15+216)&((1<<64)-1))%len(t)
    use=night!=night[h]
    if use.sum()<2 or np.ptp(t[use])<.25:return blank
    # Non-robust independent training GLS, pivoted on the test epoch.
    a=np.zeros((len(t),2,4))
    a[:,0,0]=a[:,1,2]=1.
    a[:,0,1]=a[:,1,3]=t-t[h]
    w=np.linalg.inv((j[use]*(s2[use]+2500.)[:,None,:])@j[use].transpose(0,2,1))
    b=np.einsum('nap,nab->pnb',a[use],w)
    try:
        pred=np.linalg.solve(np.einsum('pnb,nbq->pq',b,a[use]),b.reshape(4,-1))
    except np.linalg.LinAlgError:return blank
    op=np.zeros((2,len(t),2))
    op[:,use]=-pred[[0,2]].reshape(2,-1,2)
    op[:,h]=np.eye(2)
    op=np.einsum('ij,jna->ina',np.linalg.inv(j[h]),op)
    r=np.einsum('pni,ni->p',op,f.residual)
    weights=np.einsum('pni,nij->pnj',op,j)**2
    raw=(weights*s2).sum((1,2))
    unit=weights.sum((1,2))
    effect=np.einsum('pni,ndi->dp',op,refdraw+dev)
    common=effect.var(0,ddof=1)+(np.einsum('pni,nij->pj',op,photo)**2).sum(1)
    band=BANDS.index(kind[h]) if kind[h] in BANDS else len(BANDS)-1
    return np.r_[band,len(np.unique(night)),r,raw,unit,common]

def variance(G,t,fit,H,j,refdraw,dev,photo,prior,model):
    """PM influence H is already rotated to the source basis. Negative
    response to subtracted group and target offsets. Draw order never permuted."""
    kind=np.asarray(G['kind'])
    _,night=np.unique(G['night'],return_inverse=True)
    night=night.ravel()
    s2=np.square(np.column_stack([G['sigma_east_mas'],G['sigma_north_mas']]).astype(float))
    A=np.einsum('pni,nij->pnj',H,j)
    w=s2/fit.weight[:,None]
    early=kind=='APO/r'
    sd=np.einsum('pni,ni,qni->pq',A,w*early[:,None],A)
    ns=np.einsum('pni,ni,qni->pq',A,w*(~early)[:,None],A)
    floor=np.einsum('pni,n,qni->pq',A,2500./fit.weight,A)
    z=-np.einsum('pni,ndi->dp',H,refdraw)
    u=-np.einsum('pni,ndi->dp',H,dev)
    z-=z.mean(0)
    u-=u.mean(0)
    draw=z+u
    cross=z.T@u/(len(z)-1.)
    d=np.einsum('pni,nij->pj',H,photo)
    T=np.zeros((2,2))
    if prior is not None:
        Q=np.einsum('pni,nij->pj',H,prior)
        T=Q@Q.T
    parts=np.array([sd,ns,floor,z.T@z/(len(z)-1),u.T@u/(len(z)-1),cross+cross.T,d@d.T,T])
    cov=sd+ns+floor+draw.T@draw/(len(z)-1)+d@d.T+T
    alt=sd+ns+floor*((model or {}).get('floor_mas',50.)/50.)**2+draw.T@draw/(len(z)-1)+d@d.T+T
    power=np.bincount(night,weights=np.sqrt(np.sum(A*A,axis=(0,2))))
    support=np.array([len(t),len(power),np.ptp(t),power.max()/power.sum(),fit.weight.min(),fit.weight.mean()])
    noise=np.full(len(NOISE),np.nan)
    if model is None and len(power)>=3 and G['sample'][0]=='test':
        noise=_leave(G,t,fit,j,s2,night,kind,refdraw,dev,photo)
    return dict(cov=cov.ravel(),draw=draw.ravel(),components=parts[:,[0,0,1],[0,1,1]].ravel(),
                altcov=alt.ravel(),noise=noise,support=support)

def _scale(z):
    out=dict(n=len(z))
    if len(z)<20:return out
    r=np.abs(z[:,2:4])
    v=z[:,4:6]+z[:,8:10]
    unit=z[:,6:8]
    def width(x):return float(np.median(r/np.sqrt(v+x*x*unit))/.674489750196)
    lo,hi=5.,100.
    for _ in range(22):
        m=(lo+hi)/2
        if width(m)>1:lo=m
        else:hi=m
    out.update(width50=width(50),estimate_mas=(lo+hi)/2,median_abs_mas=np.median(r,axis=0).tolist())
    return out

def train(df):
    g=df[df['sample']=='test']
    if not len(g):return dict(floor_mas=50.,n=0)
    a=np.stack(g.Jnoise)
    good=np.isfinite(a).all(1)
    z=a[good]
    q=_scale(z)
    q['floor_mas']=q['estimate_mas'] if len(z)>=200 else 50.
    q['by_kind']={band:_scale(z[z[:,0]==i]) for i,band in enumerate(BANDS)}
    q['by_mag']={str(v):_scale(z[g.r.to_numpy()[good].astype(float)//1==v]) for v in range(15,22)}
    q['by_night_count']={str(v):_scale(z[(z[:,1]>=v)&(z[:,1]<h)]) for v,h in [(3,6),(6,15),(15,1e9)]}
    q['by_span']={str(v):_scale(z[(a>=v)&(a<h)]) for a in [np.stack(g.Jsupport)[good,2]]
                   for v,h in [(0,5),(5,10),(10,15),(15,1e9)]}
    return q

def _mad(x):
    return np.median(abs(x-np.median(x,axis=0)),axis=0)*1.4826022185

def _covers(y,c):
    diag=np.diagonal(c,axis1=1,axis2=2)
    z=y/np.sqrt(diag)
    x,b=c[:,0,0],c[:,0,1]
    d=c[:,1,1]
    det=x*d-b*b
    if not np.all((det>0)&(x>0)):raise ValueError('non-positive PM covariance')
    r2=(y[:,0]**2*d-2*y[:,0]*y[:,1]*b+y[:,1]**2*x)/det
    flags=np.column_stack([abs(z)<1,abs(z)<1.95996398454,r2<-2*np.log(1-.6827),r2<-2*np.log(.05)])
    return dict(coverage=flags.mean(0),sigma=np.median(np.sqrt(diag),0),median_z=np.median(z,0),
                nmad_z=_mad(z),mahal=np.quantile(np.sqrt(np.maximum(0,r2)),[.5,.6827,.95,.99])),flags

def _ci(flags,group):
    code,n=pd.factorize(group)
    if (code<0).any() or len(n)<5:return dict(groups=len(n))
    bins=np.column_stack([np.bincount(code,weights=x) for x in flags.T])
    counts=np.bincount(code)
    jk=(bins.sum(0)-bins)/(len(code)-counts[:,None])
    hw=1.96*np.std(jk,0)*np.sqrt(len(n)-1)
    return dict(groups=len(n),ci95=np.clip(np.column_stack([flags.mean(0)-hw,flags.mean(0)+hw]),0.,1.))

def _clusters(y,c,d,group):
    code,n=pd.factorize(group)
    if (code<0).any():return {}
    count=np.bincount(code)
    keep=count>=15
    if not np.any(keep):return dict(groups=0)
    def agg(x):
        return np.column_stack([np.bincount(code,weights=z) for z in x.reshape(len(x),-1).T])[keep]
    a=count[keep,None]
    draws=(agg(d)/a).reshape(len(a),-1,2)
    shared=np.einsum('ndi,ndj->nij',draws,draws)/(draws.shape[1]-1)
    single=np.einsum('ndi,ndj->nij',d,d)/(d.shape[1]-1)
    ind=(agg(c-single)/a**2).reshape(-1,2,2)
    naive=(agg(c)/a**2).reshape(-1,2,2)
    mu=agg(y)/a
    return dict(groups=len(a),median_n=np.median(a),bias=np.median(mu,0),nmad=_mad(mu),
                **{k:np.median(v,0) for k,v in [('common',shared),('independent',ind),
                   ('total',shared+ind),('naive',naive)]})

def _summary(g,m,model):
    if len(g)<10:return {'n':len(g)}
    y=g[[m+'e',m+'n']].to_numpy(float)
    c=np.stack(g[m+'cov']).reshape(-1,2,2).astype(float)
    parts=np.stack(g[m+'components']).reshape(-1,len(TERMS),3)
    sup=np.stack(g[m+'support'])
    out=dict(n=len(g),terms_mean=parts.mean(0),terms_median=np.median(parts,0),
             support=np.quantile(sup,[.1,.5,.9],axis=0))
    ext=np.zeros_like(c)
    if g['sample'].iloc[0] in ('GPS1+','HLC'):
        s=g[['error_e','error_n']].to_numpy(float)
        ext[:,0,0],ext[:,1,1]=s[:,0]**2,s[:,1]**2
        out['external_var']=np.median(s*s,0)
        # Positive shared early-epoch correlation as a sensitivity case.
        f=np.sqrt(parts[:,0,[0,2]].clip(min=0))
        sens=c+ext
        sens[:,0,0]-=s[:,0]*f[:,0]
        sens[:,1,1]-=s[:,1]*f[:,1]
        good=(np.linalg.det(sens)>0)&(sens[:,0,0]>0)
        out['shared05_n']=good.sum()
        if good.any():out['shared05']=_covers(y[good],sens[good])[0]
    q=c+ext
    alt=np.stack(g[m+'altcov']).reshape(-1,2,2)+ext
    if model is not None:
        floor=parts[:,2][:,[0,1,1,2]].reshape(-1,2,2)
        alt=q+floor*((model['floor_mas']/50.)**2-1)
    out['base'],flags=_covers(y,q)
    out['alternate'],flags2=_covers(y,alt)
    out['groups']={k:_ci(np.column_stack([flags,flags2]),g[k]) for k in ('origin','early','late') if k in g}
    out['p68']=np.quantile(np.linalg.norm(y,axis=1),.68)
    out['bias']=np.median(y,0)
    out['nmad']=_mad(y)
    if {'jsee','jsen'}.issubset(g):
        published=g[['jsee','jsen']].to_numpy(float)
        ok=np.isfinite(published).all(1)&(published>0).all(1)
        out['published_n']=ok.sum()
        if ok.any():
            # Same J production axis errors + J's projected Gaia error for ALL point estimates.
            jparts=parts if m=='J' else np.stack(g.Jcomponents).reshape(-1,len(TERMS),3)
            se=np.sqrt(published[ok]**2+jparts[ok,-1][:,[0,2]]+ext[ok][:,[0,1],[0,1]])
            out['published_ratio']=np.median(np.sqrt((c[ok][:,[0,1],[0,1]]-parts[ok,-1][:,[0,2]]).clip(min=0))/published[ok],0)
            out['published_axis68']=(abs(y[ok])<se).mean(0)
            out['published_axis95']=(abs(y[ok])<1.95996398454*se).mean(0)
    if 'origin' in g:
        out['means']=_clusters(y,q,np.stack(g[m+'draw']).reshape(-1,48,2),g.origin)
    return out

def summarize(df,modes,stage):
    from .unified_model_v212 import clean
    model=train(df) if stage=='dev' else None
    out=dict(stage=stage,terms=TERMS,support=SUPPORT,training=model,
             coverage=['68E','68N','95E','95N','68ellipse','95ellipse'],samples={})
    for sample,g in df.groupby('sample'):
        valid=np.isfinite(g[[m+a for m in modes for a in 'en']].to_numpy(float)).all(1)
        if sample in ('GPS1+','HLC'):
            se=g[['error_e','error_n']].to_numpy(float)
            valid&=(np.isfinite(se)&(se>0)).all(1)
        g=g[valid]
        if not len(g):continue
        sup=np.stack(g.Jsupport)
        mode=g['mode'].astype(str)
        joint=mode.str.startswith('joint').to_numpy()
        zone=g.zone.eq(3).fillna(False).to_numpy(dtype=bool)
        density=g.groupby('origin').sid.transform('size').to_numpy()
        bins={'all':np.ones(len(g),bool),'joint':joint&zone,'primary':(mode=='joint_multi_epoch').to_numpy()&zone,
              'nsc':mode.str.lower().str.startswith('nsc').to_numpy(),
              'double':(mode=='joint_two_epoch').to_numpy()&zone,
              'short':sup[:,2]<10,'long':sup[:,2]>=10,'few_nights':sup[:,1]<6,'many_nights':sup[:,1]>=6,
              'sparse':density<np.median(density),'dense':density>=np.median(density)}
        r=g.r.to_numpy(float)
        if sample=='held' and 'plotmag' in g:r=g.plotmag.to_numpy(float)
        for a in range(15,24):
            mag=(r>=a)&(r<min(a+1.,23.5))
            bins[f'r{a}']=mag
            bins[f'p{a}']=bins['primary']&mag
        bins['unknown']=~np.isfinite(r)
        bins['bright']=r<20
        bins['faint']=(r>=21)&(r<23.5)
        out['samples'][sample]=dict(n_before=len(valid),n=len(g),median_block_n=np.median(density),bins={
            name:{m:_summary(g[mask],m,model) for m in modes} for name,mask in bins.items() if mask.any()})
    return clean(out)
