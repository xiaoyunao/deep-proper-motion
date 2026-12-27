"""Only the frozen input panels. Store full conditional states, not just marginal PM errors."""
from .stellar_pair_v222 import *
import pickle

def versions(g,k,net):
    j=dict(layers(g,k,{},['J']))['J']
    p=native(g)
    z,w=grid.lookup(g,k)
    sd=g.kind.eq('APO/r').to_numpy()
    shift=(p@z[...,None])[...,0]
    noise=w@p.transpose(0,2,1)
    yield 'J',*j
    for name,mask in zip(FOUR[1:],[sd,~sd,np.ones(len(g),bool)]):
        yield name,j[0]-shift*mask[:,None],j[1]+noise*mask[:,None,None],j[2]
    for h,name in enumerate(HH):
        y=j[0]-shift*sd[:,None]
        n=j[1]+noise*sd[:,None,None]
        for names,vals,_ in net[1]:
            i=names.get_indexer(g.group)
            ok=i>=0
            y[ok]-=vals[h][i[ok],0]
            n[ok]+=vals[h][i[ok],1:]
        yield name,y,n,j[2]

def saved(o,k):
    return D/('private_net_'+key((o,k))[:22]+'.pkl')

def cov4(fit,m,n,p,c,early):
    st=old.icrs_motion(*fit.coeff,m[0])
    H=np.einsum('ij,jna->ina',st['state_jacobian'],fit.influence)
    q=-np.einsum('pni,ndi->dp',H,n)
    ph=np.einsum('pni,nij->pj',H,p)
    a=np.einsum('pni,nij,qnj->npq',H,c/fit.weight[:,None,None],H)
    parts=np.array([a[early].sum(0),a[~early].sum(0),np.cov(q.T),ph@ph.T])
    assert np.linalg.eigvalsh(parts.sum(0)).min()>0
    return parts,q,st['pm_icrs_masyr']

def piece(task):
    ix,k,indices=task
    cache=D/('private_'+SIG+'_%03d'%ix)
    cache.mkdir(exist_ok=True)
    fn=cache/'done.json'
    if fn.exists():
        z=read_summary(fn)
        if all(digest(cache/v)==u for v,u in z['sha'].items()):return z
    f=DATA.iloc[indices]
    path=saved(f.origin.iat[0],k)
    if ACTION in ('dev','eval'):
        net,audit=network(f,k)
        path.write_bytes(pickle.dumps(net))
    else:
        net=pickle.loads(path.read_bytes()) if path.exists() else (None,[])
        audit={'accepted':[],'shared':len(net[1])}
    print('network',ix,len(net[1]),flush=True)
    record={}
    g=f[~f.role.isin(['ref','anchor','train','repeat'])].sort_values(['sid','observation_time']).reset_index(drop=True)
    assert len(g)
    m=old.prod.CTX[1][k]
    _,t,c,j,_,_=old.apply(g,m,old.prod.CTX[2])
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
    rb=g.group.isin([v for names,_,_ in net[1] for v in names])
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
    bundle={}
    for lab,y,n,p in versions(g,k,net):
        parts=[];weights=[];states=[];common4=[];preds=[];halves=[]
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
            part,noise,actual=cov4(fit,m,n[s],p[s],c[s],early)
            parts.append(part);weights.append(fit.weight);common4.append(noise)
            states.append([*fit.coeff[0],*actual])
            draws=-noise[:,[1,3]]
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
            hold=[]; pr=[]
            for early_mode in (False,True):
                pred0=archive.predict(t[s],y[s],c[s],j[s],n[s],p[s],early,night[s],runs[s],int(keys[h]),early_mode)
                pr.extend([pred0['Te'],pred0['Tn'],*pred0['W']] if pred0 else [np.nan]*6)
                hold.append(np.hypot(pred0['Te'],pred0['Tn']) if pred0 else np.nan)
            direct=(old.icrs_motion(*fit.coeff,m[0])['pm_icrs_masyr']-truepm[l]) if role=='test' else np.full(2,np.nan)
            preds.append(pr)
            syn.append(-draws)
            halves.append(split_track(early,runs[s],night[s],t[s],y[s],c[s],n[s],p[s],m) if role in ('ordinary','HLC','GPS1+') else [np.nan]*6)
            rec.append((*direct,*pm,V[0,0],V[0,1],V[1,1],np.linalg.norm(pred),np.max(abs(fit.weight-ww)),*hold,*(pm+(ext[l] if role in ('GPS1+','HLC') else 0)-jpm-pred),*fit.coeff[0]))
        for tail,vv in [('cov',parts),('wt',np.concatenate(weights)),('state',states),('response',common4),('pred',preds),('halves',halves)]:
            bundle[lab+tail]=np.array(vv)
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
    np.savez(cache/'full.npz',**bundle)
    olddir=base.D/('private_'+PRIOR['signature']+'_%03d'%ix)
    assert digest(olddir/'pm')==read_summary(olddir/'done.json')['sha']['pm']
    hist=pd.read_parquet(olddir/'pm')
    a0=table[table.label.isin(FOUR)].set_index(['sid','label'])
    diff=a0-hist.set_index(['sid','label']).loc[a0.index]
    record['previous']=diff.abs().max().fillna(0).to_dict()
    assert diff.abs().max().max()<1e-6
    record['net']=digest(path) if path.exists() else None
    files={'full.npz':digest(cache/'full.npz'),'syn.npz':digest(cache/'syn.npz')}
    for name,df in [('positions',v),('pm',table),('src',data)]:
        df.to_parquet(cache/name,index=False)
        files[name]=digest(cache/name)
    note=clean(dict(record=record,sha=files,n=len(a),visits=len(g),frames=audit,jerror=data.jerr.max(),gauge=data.gauge.max(),strict=data.strict.sum(),positions=len(v)))
    save_json(fn,note)
    print(ix,len(a),len(net[1]),note['jerror'],flush=True)
    return note


def split_track(early,runs,night,t,y,c,n,p,m):
    empty=[np.nan]*6
    if min(len(np.unique(runs[early])),len(np.unique(night[~early])))<2:return empty
    tag=np.zeros(len(t),int)
    for mask,labels in [(early,runs),(~early,night)]:
        tag[mask]=np.unique(labels[mask],return_inverse=True)[1].ravel()%2
    value=0.;ind=0.;draw=0.;photo=0.
    for i in [0,1]:
        a=tag==i
        if np.ptp(t[a])<.5:return empty
        fit,pm,H=old.trial(t[a],y[a],c[a],m[0])
        h=H*(-1)**i
        value+=pm*(-1)**i
        ind+=np.einsum('pni,nij,qnj->pq',h,c[a]/fit.weight[:,None,None],h)
        draw+=np.einsum('pni,ndi->dp',h,n[a])
        photo+=np.einsum('pni,nij->pj',h,p[a])
    return [*value,*(ind+np.cov(draw.T)+photo@photo.T).ravel()]

def run(action):
    global DATA,SIG,ACTION,PRIOR
    ACTION=action
    PRIOR=read_summary(base.D/(action+'.json'))
    DATA=base.panel(action)
    SIG=action+key(PRIOR['files']+digest(Path(__file__))+digest(Path(__file__).with_name('stellar_pair_v222.py')))[:12]
    chunks=[(i,k,v) for i,((o,k),v) in enumerate(DATA.groupby(['origin','component']).indices.items())]
    print('chunks',len(chunks),SIG)
    with old.ProcessPoolExecutor(max_workers=min(16,int(os.environ['SLURM_CPUS_PER_TASK'])//2),mp_context=old.get_context('fork')) as ex:
        done=list(ex.map(piece,chunks))
    out=dict(records=[q['record'] for q in done],files=key(str([q['sha'] for q in done])),signature=SIG,blocks=len(done),jerror=max(x['jerror'] or 0 for x in done),gauge=max(x['gauge'] for x in done),
             frames=[x['frames'] for x in done],**{q:sum(x[q] for x in done) for q in ['n','strict','visits','positions']})
    save_json(D/(action+'.json'),clean(out))

if __name__=='__main__':
    for action in sys.argv[1:]:run(action)
