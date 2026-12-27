"""Paired full refits. Offset arrays are subtracted quantities; network RHS uses signed residuals."""
from .stellar_work_v220 import (np,pd,sp,B,os,sys,old,archive,grid,native,project,years,design,
    save_json,clean,read_summary,sign,key,Path,digest,peel,system,projectors,perturb,kernels,gauge,BANDS,CORE)
from . import stellar_work_v220 as prev
D=B/'v2.21'

# Joint DCR, early magnitude, late magnitude
FLAGS={'J':(0,0,0),'joint':(1,0,0),'SN':(0,1,1),'S':(0,1,0),'mix':(1,1,1),
       'badmix':(1,0,1),'z0':(0,0,0),'zk':(0,0,0)}
PARENT={'local':'J','star':'J','prior':'J','starK':'joint','starM':'SN',
        'old':'badmix','sign':'badmix','switch':'mix','all':'mix','oldstar':'J'}
FOUR=['J','T10','T01','T']
C=FOUR+list(FLAGS)[1:]+list(PARENT)

def residual(n,w,ph,legacy):
    return w+(n+ph if legacy else -n-ph)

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
        useK,early,late=FLAGS[label]
        cb=b.copy();dd=dr.copy()
        if useK or label=='zk':
            source='joint'
            vals=params[source]
            sup=np.array([u['n']>=100 and u['night']>=5 for u in vals['support']])
            if label=='zk':sup[:2]=False
            if min(vals['eig'])<=1.e-8*max(vals['eig']):sup[:]=False
            cb[CORE[sup]]=np.asarray(vals['b'])[sup]
            dd[:,CORE[sup]]=perturb(params,source)[:,sup]
        if label=='z0':cb[8]=0;dd[:,8]=0
        y=Z-(p@X)@cb
        noise=m[3][ix]+((p@X)@dd.T).transpose(0,2,1)
        photo=p@np.stack([dX[0]@cb*col[:,None],dX[1]@cb*err[:,None]],axis=2)
        if early or late:
            on=mag & np.where(sd,bool(early),bool(late))
            mat=(p@a)*on[:,None,None]
            change=mat@params['mag']['b']-(p@dX[1])@cb*on[:,None]
            y-=change*g.dm.to_numpy()[:,None]
            photo[:,:,1]+=change*err[:,None]
            noise+=((mat@perturb(params,'mag').T)*g.dm.to_numpy()[:,None,None]-((p@X[:,:,M])@dd[:,M].T)*on[:,None,None]).transpose(0,2,1)
        yield label,(y,noise,photo)

def verify(g,q):
    u={}
    sd=g.kind.eq('APO/r').to_numpy()
    for i in range(3):
        err=(q['mix'][i]-q['joint'][i])-(q['SN'][i]-q['J'][i])
        assert np.max(abs(err))<1e-5 and np.max(abs(err[sd]),initial=0)<1e-7
        assert np.array_equal(q['mix'][i][sd],q['SN'][i][sd])
    for name,idx in g.groupby('kind').indices.items():
        u[name]=[len(idx)]+[int((np.linalg.norm((q[b][0]-q['J'][0])[idx],axis=1)>1e-6).sum()) for b in ['S','SN','badmix','mix'] if b in q]+[
            abs(((q['mix'][i]-q['joint'][i])-(q['SN'][i]-q['J'][i]))[idx]).max() for i in range(3)]
    return u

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
            data=dict(layers(f,k,params,labels))
            checks.append(verify(f,data))
            for name,(y,N,ph) in data.items():
                for legacy in [False,True]:
                    t=residual(N,w,np.einsum('nip,pnd->ndi',ph,rng_ph(f.sid.to_numpy())),legacy)
                    d[name,legacy]=np.concatenate([y[:,None,:],t],axis=1)
            return np.concatenate([f[['dxe','dxn']].to_numpy()[:,None,:],(pr@ga[codes]).transpose(0,2,1)],axis=1)
        def rng_ph(i):
            return np.stack([kernels.phot_noise(i,'gi'),kernels.phot_noise(i,'r')])
        ga={};st={}
        checks=[]
        labs=['J','mix','joint','SN','badmix']
        targets(ref,ga,labs)
        truth=targets(star,st,labs)
        def save(n,z):result.setdefault(n,[]).append((labels,z.reshape(len(labels),49,2)))
        for legacy in (True,False):
            B0=gr(ga['J',legacy])
            if not legacy:
                save('local',W@B0)
                save('prior',R@U@ar(st['J',False]-truth)+F@B0)
            mapping={'J':'oldstar','mix':'switch','badmix':'old'} if legacy else {'J':'star','mix':'all','badmix':'sign','joint':'starK','SN':'starM'}
            for lab,name in mapping.items():
                save(name,R@P@sr(st[lab,legacy])+F@B0)
        B0=gr(ga['J',False])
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
        fd={}
        if not audit:
            # Rebuild RHS at both signs. Units are mas per one synchronized input draw.
            for tag,mat,rhs,val in [('local',W,gr,ga['J',False]),('free',R@P,sr,st['J',False]),
                    ('prior',R@U,ar,st['J',False]-truth),('all',R@P,sr,st['mix',False]),('drift',F,gr,ga['J',False])]:
                t0=val[:,0]-val[:,0].mean(0)
                v=val[:,1]
                fd[tag]=[float(abs(mat@((rhs(t0+h*v)-rhs(t0-h*v))/(2*h))-mat@rhs(v)).max()) for h in [.001,.002]]
        audit.append(dict(checks=checks,fd=fd,groups=len(labels),stars=star.sid.nunique(),galaxies=ref.sid.nunique(),condition=condition,
          max_injected_mas=np.abs(inj).max(0),mismatch_mas=np.abs(bad).max(0),
          group_rms=np.std(sig),group_error=np.std(recovery.ravel()-sig),drift=np.ptp((F@(B0-G@(P@sr(st['J',False]))))[:,:2],axis=0),
          neff=np.percentile((se.T@sw)**2/(se.T@(sw**2)),[0,50,100])))
    return result,audit


def versions(g,k,params,net,record):
    mini=g.split.iloc[0] in ['inside','outside']
    q=dict(layers(g,k,params,['J'] if mini else FLAGS))
    if not mini:record['verify']=verify(g,q)
    j=q['J']
    p=native(g)
    z,w=grid.lookup(g,k)
    shift=(p@z[...,None])[...,0]
    noise=w@p.transpose(0,2,1)
    sd=g.kind.eq('APO/r').to_numpy()
    yield 'J',*j
    for label,mask in zip(FOUR[1:],[sd,~sd,np.ones(len(g),bool)]):
        yield label,j[0]-shift*mask[:,None],j[1]+noise*mask[:,None,None],j[2]
    if mini:return
    for lab,(y,n,p) in q.items():
        if lab!='J':yield lab,y,n,p
        for v,b in PARENT.items():
            if b!=lab:continue
            a,h=y.copy(),n.copy()
            for groups,values in net.get(v,[]):
                i=groups.get_indexer(g.group)
                ok=i>=0
                a[ok]-=values[i[ok],0]
                h[ok]+=values[i[ok],1:]
            yield v,a,h,p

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
    record={}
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
    spec=old.prod.REG[g.origin.iat[0]]['spec']
    data['edge']=np.minimum.reduce([(data.ra-spec['ra'][0])%360,(spec['ra'][1]-data.ra)%360,data.dec-spec['dec'][0],spec['dec'][1]-data.dec])
    data['seeing']=g.groupby('sid').fwhm.median().to_numpy()
    data['shape']=g.groupby('sid')['shape'].first().to_numpy()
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
    for lab,y,n,p in versions(g,k,PARAMS,net,record):
        if lab in FOUR:
            changed=np.linalg.norm(y-yd,axis=1)>1e-5
            data[lab+'app']=np.add.reduceat(changed.astype(int),idx[:-1])
            if lab=='J':j0=y,n
            if lab=='T10':d0=y-j0[0],n-j0[1]
            if lab=='T01':d1=y-j0[0],n-j0[1]
            if lab=='T':
                record['add']=[abs(x-b-c-d).max() for x,b,c,d in zip((y,n),j0,d0,d1)]
                assert max(record['add'])<1e-6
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
            rec.append((*direct,*pm,V[0,0],V[0,1],V[1,1],np.linalg.norm(pred),np.max(abs(fit.weight-ww)),*hold,*(pm+(ext[l] if role in ('GPS1+','HLC') else 0)-jpm-pred),*fit.coeff[0]))
        arrays[lab]=np.array(syn,np.float32)
        rows.append(pd.DataFrame(rec,columns='de dn e n ve ven vn reweight wdiff hn hs le ln x y'.split()).assign(label=lab,sid=data.sid))
    data['early late runs nights span jerr gauge info'.split()]=pd.DataFrame(meta)
    table=pd.concat(rows,ignore_index=True)
    cube=table.set_index(['sid','label']).reindex(pd.MultiIndex.from_product([data.sid,FOUR]))[['le','ln']].to_numpy().reshape(-1,4,2)
    record['linear']=np.abs(cube[:,3]-cube[:,2]-cube[:,1]+cube[:,0]).max()
    assert record['linear']<1e-6
    if 'old' in arrays:
        t1=table.set_index(['sid','label'])[['e','n','x','y']]
        for l1,l2 in [('old','sign'),('switch','all'),('oldstar','star')]:
            np.testing.assert_allclose(t1.xs(l1,level=1),t1.xs(l2,level=1),rtol=0,atol=1.e-8)
    assert np.isfinite(table[['e','n']]).all().all()
    np.savez(cache/'syn.npz',**arrays)
    files={'syn.npz':digest(cache/'syn.npz')}
    for name,df in [('positions',v),('pm',table),('src',data)]:
        df.to_parquet(cache/name,index=False)
        files[name]=digest(cache/name)
    note=clean(dict(record=record,sha=files,n=len(a),visits=len(g),frames=audit,jerror=data.jerr.max(),gauge=data.gauge.max(),strict=data.strict.sum(),positions=len(v)))
    save_json(fn,note)
    print(ix,len(a),len(audit),note['jerror'],flush=True)
    return note

def panel(action):
    if action in ['dev','eval']:return prev.load(action)
    assert action in ('inside','outside') and os.environ['SLURM_JOB_ID'] and digest(B/'v2.12/release.json')==old.BASE
    p=D/'private_lock.parquet'
    assert digest(p)==read_summary(D/'lock.json')['source']
    f=pd.read_parquet(p,filters=[('split','=',action)])
    old.prod.setup(B)
    old.ker.ND=48
    grid.D=B/('v2.19' if action=='outside' else 'v2.17')
    grid.LOOKUP.clear()
    for k in f.component.unique():grid.prepare_lookup(k)
    old.setup_targets(f)
    return f

def narrow(f):
    g=f[f.role.eq('train')&f.r.between(17,20.5)]
    h=[prev.partial(x,True,True) for _,x in g.groupby(['origin','component'])]
    h=[x for x in h if x is not None]
    def fit(h):return np.linalg.pinv(h[:-1,:-1],hermitian=True,rcond=1e-8)@h[:-1,-1]
    s=sum(h)
    return dict(coef=fit(s),jack=np.std([fit(s-x) for x in h],axis=0)*np.sqrt(len(h)-1),blocks=len(h),
                faint={b:[t.sid.nunique(),len(t),t.group.nunique()] for b,t in g[g.r.ge(19.5)].groupby('kind')})
def run(action):
    global DATA,PARAMS,SIG
    lock=prev.D if action in ['dev','eval'] else D
    DATA=panel(action)
    PARAMS=read_summary(prev.D/'train.json')
    terms=old.prod.CTX[2]['terms']
    print(terms)
    assert terms[:12]==[[b,q,'point'] for b in BANDS for q in ['dcr','ce','me','mn']]
    SIG=action+key(digest(lock/'private_lock.parquet')+digest(prev.D/'train.json')+digest(Path(__file__)))[:12]
    if action=='dev':save_json(D/'narrow.json',clean(narrow(DATA)))
    chunks=[(i,k,v) for i,((o,k),v) in enumerate(DATA.groupby(['origin','component']).indices.items())]
    with old.ProcessPoolExecutor(max_workers=min(14,int(os.environ['SLURM_CPUS_PER_TASK'])//2),mp_context=old.get_context('fork')) as ex:
        done=list(ex.map(piece,chunks))
    out=dict(records=[q['record'] for q in done],files=key(str([q['sha'] for q in done])),signature=SIG,blocks=len(done),jerror=max(x['jerror'] or 0 for x in done),gauge=max(x['gauge'] for x in done),
             frames=[u for x in done for u in x['frames']],**{q:sum(x[q] for x in done) for q in ['n','strict','visits','positions']})
    save_json(D/(action+'.json'),clean(out))

if __name__=='__main__':
    for action in sys.argv[1:]:run(action)
