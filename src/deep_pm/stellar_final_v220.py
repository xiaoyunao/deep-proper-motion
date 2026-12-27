"""Separate P2 identifiability and P3 pre-calibration injections on locked copies."""
import sys
from .stellar_work_v220 import (old,load,D,B,pd,np,years,sp,save_json,clean,read_summary,native,
    projectors,system,peel,grouped,sign,partial,BANDS)
from . import stellar_stats_v220 as stats
from .stellar_groups_v219 import _geometry,ngc

def inject(work):
    k,ix=work
    f=F.iloc[ix]
    c=peel(f)
    if not len(c):return []
    names=pd.Index(sorted(c.group.unique()))
    v=c[c.role.eq('anchor')]
    E=sp.csr_matrix((np.ones(len(v)),(pd.factorize(v.sid)[0],names.get_indexer(v.group))))
    count,lab=sp.csgraph.connected_components(E.T@E)
    out=[]
    for u in range(count):
        labels=names[lab==u]
        if not 3<=len(labels)<=550:continue
        x=c[c.group.isin(labels)]
        ref=x[x.role.eq('ref')];s=x[x.role.eq('anchor')]
        t=years(x.groupby('group').observation_time.mean().loc[labels])
        t-=t.mean()
        G,gr,gw,ge=system(ref,labels,'galaxy')
        S,sr,sw,se=system(s,labels,'free')
        A,ar,aw,ae=system(s,labels,'prior')
        if np.linalg.matrix_rank(G,tol=max(np.diag(G))*1.e-9)!=len(G)-1:continue
        try:P,H,cond=projectors(S,G,t);U=projectors(A,G,t)[0]
        except ValueError:continue
        R=np.eye(len(t))-H@G
        y=s[['jx','jy']].to_numpy()
        truth=s[['dxe','dxn']].to_numpy()
        g=ref[['jx','jy']].to_numpy()
        corr=R@P@sr(y)+H@gr(g)
        # Gaia trajectory curvature from the five-parameter solution; remove only its non-linear part.
        px=R@P@sr(truth)
        sig=25*np.sin(13*np.arange(len(t)))
        sig-=np.c_[np.ones(len(t)),t]@np.linalg.lstsq(np.c_[np.ones(len(t)),t],sig,rcond=None)[0]
        pos=s.rename(columns={'ra_deg':'ra','dec_deg':'dec'})
        ctr=np.median(ngc.unit(pos.ra,pos.dec),0)
        ctr/=np.linalg.norm(ctr)
        xy,_=_geometry(pos,ctr)
        scale=max(.01,abs(xy[:,0]).max())
        slope=xy[:,0]/scale
        unit=np.eye(2)
        def shift(f,x,axis):
            return (native(f)@axis)*(5*(years(f.observation_time)-2015.5)*x)[:,None]
        targets=f[f.role.isin(['test','QSO','ordinary','cluster'])]
        use=targets[targets.group.isin(labels)].drop_duplicates('sid').groupby('role').head(16)
        cases=[]
        for sid,q in targets[targets.sid.isin(use.sid)].groupby('sid'):
            j=native(q);yr=years(q.observation_time)
            e=labels.get_indexer(q.group)
            if not (e>=0).any():continue
            grad=float(_geometry(q.rename(columns={'ra_deg':'ra','dec_deg':'dec'}),ctr)[0][:,0].mean()/scale)
            yy=q[['jx','jy']].to_numpy()-np.where((e>=0)[:,None],corr[e],0.)
            var=2500+q[['sigma_east_mas','sigma_north_mas']].to_numpy()**2
            cov=(j*var[:,None,:])@j.transpose(0,2,1)
            cases.append((q,grad,e,yy,cov,yr))
        for grad_case in [False,True]:
            for axis in unit:
                kick=shift(s,slope if grad_case else 1,axis)
                d=(R@P@(sr(y+kick)-sr(y-kick)))/2
                miss=R@U@ar(kick)
                group=sig[:,None]*axis
                response=(R@P@(sr(y+se@group)-sr(y-se@group))+H@(gr(g+ge@group)-gr(g-ge@group)))/2
                for q,grad,e,yy,cov,yr in cases:
                    static=q.role.iat[0]=='QSO'
                    amp=0. if static else grad if grad_case else 1.
                    def take(v):return np.where((e>=0)[:,None],v[e],0.)
                    direct=shift(q,amp,axis)
                    def fit(y):return old.trial(yr,y,cov,old.prod.CTX[1][k][0])[1]
                    def slope2(d):return (fit(yy+d)-fit(yy-d))/2
                    change=slope2(direct-take(d))
                    out.append(dict(origin=q.origin.iat[0],role=q.role.iat[0],grad=grad_case,axis=int(axis[1]),amp=amp*5,
                        recovered=change@axis,cross=change@axis[::-1],mismatch=slope2(direct-take(miss))@axis,
                        offset=np.linalg.norm(slope2(take(group))),left=np.linalg.norm(slope2(take(group-response))),
                        parallax=np.linalg.norm(fit(yy+take(px))-fit(yy))))
    return out

def endpoint(f):
    """Residual information of two translations after profiling line and group offsets.
    Common plane convention for the exact gauge test. Include band-colour nuisance."""
    sd=f.kind.eq('APO/r').to_numpy()
    t=years(f.observation_time)-2015.5
    ids=pd.factorize(f.sid)[0]
    groups=pd.factorize(f.group)[0]
    if not sd.any() or sd.all() or len(f)<10 or groups.max()>550:return
    Z=np.stack([sd*f.dm,(~sd)*f.dm,sd*f.dc,(~sd)*f.dc,
        *[(f.kind==b)*f.dc for b in BANDS]],1)
    E=sp.csr_matrix((np.ones(len(f)),(np.arange(len(f)),groups)))
    Z=sp.hstack([sp.csr_matrix(Z),E],format='csr')
    w=1/(2500+f.sigma_east_mas.to_numpy()**2)
    u=np.c_[np.ones(len(t)),t]
    V=sp.csr_matrix((u.ravel(),(np.repeat(np.arange(len(f)),2),(ids[:,None]*2+np.arange(2)).ravel())))
    W=Z.multiply(w[:,None])
    G=V.T@W
    H=(Z.T@W-G.T@sp.block_diag(np.linalg.pinv(grouped(w[:,None,None]*u[:,:,None]*u[:,None,:],ids),hermitian=True))@G).toarray()
    info=H[:2,:2]-H[:2,2:]@np.linalg.pinv(H[2:,2:],hermitian=True,rcond=1e-9)@H[2:,:2]
    return (info+info.T)/2

def task(arg):
    k,i=arg
    f=F.iloc[i]
    a=f[f.role.isin(['train','ordinary','repeat','test'])&f.chrom&f.magok&f.pointlike].copy()
    sd=a.kind.eq('APO/r')
    n=a[sd].group.str.rsplit(':',n=1).str[0].groupby(a[sd].sid).nunique()
    one=a.sid.map(n).eq(1)
    nights=a[~sd].groupby('sid').night.nunique()
    span=a.groupby('sid').observation_time.transform(lambda v:(v.max()-v.min())/365.25)
    out={}
    for name,mask in [('all',a.sid.notna()),('one',one),('multi',~one),('few',a.sid.map(nights)<5),
                      ('many',a.sid.map(nights)>=5),('long',span>=14),('short',span<14),
                      ('DECam',a.sid.isin(a[a.kind.str.startswith('DECam/')].sid))]:
        g=a[mask]
        if not len(g):continue
        h=endpoint(g)
        if h is not None:out[name]=(g.sid.nunique(),h)
    return out
def summarize(rows):
    out={}
    z=pd.DataFrame(rows)
    for (grad,axis),g in z.groupby(['grad','axis']):
        q=g[g.role=='QSO']
        a=g[g.role!='QSO']
        out[str(grad)+str(axis)]=dict(n=len(a),static=len(q),max_static=abs(q.recovered).max(),max_cross=abs(a.cross).max(),
            offset_before=np.percentile(a.offset,68),offset_after=np.percentile(a.left,68),
            parallax_p68=np.percentile(a.parallax,68),parallax_max=a.parallax.max())
        x=out[str(grad)+str(axis)]
        for col in ('recovered','mismatch'):
            def slope(t):
                return (t.amp@t[col])/(t.amp@t.amp)
            val=slope(a)
            x[col]=dict(value=val,blocks=a.origin.nunique(),ci=stats.delete_center(val,[slope(a[a.origin!=b]) for b in a.origin.unique()]))
    return out
def contrasts(g,X):
    z=g[np.isfinite(g.obs_gi)&g.r.between(17,23.5)].copy()
    if len(z)<20:return dict(n=len(z))
    z['dim']=z.r>=22 if not z.role.eq('test').all() else z.r>=19
    z['colour']=np.floor(z.obs_gi/.5)
    z['mult']=z.runs>1
    z['span0']=np.floor(z.span/5)
    out={}
    def stats0(g):
        return np.asarray(X[g.index,:,:2])
    if z['dim'].nunique()>1:
        out['plain']=stats0(z[z['dim']]).mean(0)-stats0(z[~z['dim']]).mean(0)
    for name,cols in [('sky',['origin']),('matched',['origin','colour','mult','span0','cam'])]:
        m=[];w=[];n=0
        for _,v in z.groupby(cols):
            if v['dim'].nunique()<2:continue
            x=stats0(v[v['dim']]);y=stats0(v[~v['dim']])
            m.append(x.mean(0)-y.mean(0));w.append(min(len(x),len(y)));n+=len(v)
        out[name]=dict(n=n,weight=sum(w),cells=len(m),difference=np.average(m,axis=0,weights=w) if m else None)
    def center(X):
        a=pd.DataFrame(X)
        return (a-a.groupby(z.origin.to_numpy()).transform('mean')).to_numpy()
    design=center(z[['obs_gi','r']].to_numpy())
    y=center(stats0(z).reshape(len(z),-1))
    out['slopes']=np.linalg.lstsq(design,y,rcond=None)[0].reshape(2,-1,2)
    return out

def extra(stage):
    global F
    F=load(stage)
    pairs=[(k,i) for (_,k),i in F.groupby(['origin','component']).indices.items()]
    with old.ProcessPoolExecutor(max_workers=8,mp_context=old.get_context('fork')) as ex:
        inj=sum(ex.map(inject,pairs),[])
        info=list(ex.map(task,pairs))
    result=dict(injection=summarize(inj),rank={},uncertainty={},matched={},mask={})
    for name in sorted(set().union(*(q.keys() for q in info))):
        vals=[q[name] for q in info if name in q]
        h=sum(x[1] for x in vals)
        w,V=np.linalg.eigh(h)
        result['rank'][name]=dict(n=sum(x[0] for x in vals),eigen=w,weak=V[:,0],recoverable=np.sum(w>w.max()*1e-8))
    stats.read(stage)
    X=stats.X;g=stats.G
    obs=F[F.sid.isin(g.sid)]
    result['identity']=sign(obs[['physical_id','detection_id']])
    result['gauge']=np.percentile(g.gauge,[50,95,100])
    for role,q in g.groupby('role'):
        if role=='cluster':continue
        result['matched'][role]=contrasts(q,X)
        o=obs[obs.role.eq(role)]
        result['mask'][role]={}
        for name,v in [('k',o.pointlike&o.chrom&o.geom&o.kind.isin(BANDS)),('mag',o.pointlike&o.magok&o.chrom&o.r.between(17,20.5)&o.kind.isin(['APO/r']+BANDS))]:
            result['mask'][role][name]=dict(used=o[v].group.nunique(),total=o.group.nunique(),full=v.groupby(o.sid).all().sum())
        for key,t in [('all',q),('21',q[q.r.ge(21)&q.r.lt(22)]),('22',q[q.r.ge(22)&q.r.lt(23)])]:
            if len(t)<20:continue
            z=X[t.index,:,:2];d=stats.SYN[t.index].astype(float);d-=d.mean(2,keepdims=True)
            def theta(y):
                return np.c_[np.median(y,axis=0),np.percentile(np.linalg.norm(y,axis=2),68,axis=0)]
            u=np.stack([theta(z+d[:,:,i]) for i in range(48)])
            result['uncertainty'][role+key]=dict(conditional=theta(z),draw_sd=u.std(0,ddof=1),delta_sd=(u-u[:,0:1]).std(0,ddof=1))
    save_json(D/('extra_'+stage+'.json'),clean(result))


def transfer(job):
    j,i=job
    a=F.iloc[i]
    # Mask external motion even for Gaia stars on the matched free-motion comparison.
    a=a[a.role.isin(['train','repeat'])&a.kind.isin(BANDS)&a.chrom&a.geom].copy()
    if not len(a):return {}
    a['err']=np.hypot(a.sigma_east_mas,a.sigma_north_mas)
    a['az']=np.arctan2(a.ze,a.zn)
    pool=a.groupby('sid').agg(dict(obs_gi='first',r='first',err='median',sec_z='median',az='median',role='first'))
    cell=np.floor(pool[['obs_gi','r','err','sec_z','az']].to_numpy()/[.5,1,40,.25,1.6])
    ids=[]
    for _,u in pool.groupby(list(cell.T)):
        if u.role.nunique()!=2:continue
        ids.extend(u.groupby('role').head(u.role.value_counts().min()).index)
    d={}
    for role in ('train','repeat'):
        x=a[a.role.eq(role)]
        cases={'matched':x[x.sid.isin(ids)],'lowpx':x[x.px.abs()<1]}
        for fold in range(5):cases['night'+str(fold)]=x[x.nightfold!=fold]
        for name,q in cases.items():
            for prior in ([True,False] if role=='train' else [False]):
                h=partial(q,prior)
                if h is not None:d[name+role+str(prior)]=(q.sid.nunique(),h)
    return d

def sensitivity():
    global F
    F=load('dev')
    pairs=[(k,i) for (_,k),i in F.groupby(['origin','component']).indices.items()]
    with old.ProcessPoolExecutor(max_workers=8,mp_context=old.get_context('fork')) as ex:
        result=list(ex.map(transfer,pairs))
    out={}
    for name in sorted(set().union(*(q.keys() for q in result))):
        vals=[r[name] for r in result if name in r]
        A=sum(x[1] for x in vals)
        f=A[:3,:3]
        out[name]=dict(n=sum(x[0] for x in vals),blocks=len(vals),eig=np.linalg.eigvalsh(f),estimate=np.linalg.pinv(f)@A[:3,-1])
    save_json(D/'sensitivity.json',clean(out))

if __name__=='__main__':
    if sys.argv[1]=='train':sensitivity()
    else:extra(sys.argv[1])
