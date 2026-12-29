"""Frozen W0 / repeat, atomic contiguous materialisation. No validation PM enters fitting."""
from .count_v227 import guard,order,write,META,OUT,U,duckdb
from .intake_v226 import *
from . import intake_v226 as ingest, replay_v226 as r
from .catalogue_v226 import Research
from .motion_v226 import fit4,sandwich
from .split_v227 import sample
import json,sys,gc
from concurrent.futures import ThreadPoolExecutor
ROOT=U/'products'
START=clock()
def at():
    return [clock()-START,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss]
def catalogue_rows(cells):
    m=read_summary(OUT/'parent.json')
    with duckdb.connect() as db:
        db.execute("set threads=6;set memory_limit='8GB';set max_temp_directory_size='0B'")
        paths=[str(verified(META/f'{i:02}.parquet',h)) for i,h in enumerate(m['meta'])]
        db.read_parquet(paths).create_view('region')
        db.read_parquet(str(verified(A/'private_roles.parquet',read('v224_roles')['hashes'][1]))).create_view('roles')
        df=db.sql('select u.*,coalesce(a.spec,false) spec,coalesce(a.role,\'other\') as historical_role from region u left join roles a using(physical_id) where owner_cell in ('+','.join(map(str,cells))+') order by owner_cell,origin,physical_id').df()
    assert len(df)==sum(i['n'] for i in m['window'] if i['owner_cell'] in cells)
    assert df.physical_id.is_unique and df.component.eq(0).all()
    return df
def obtain(path,f,parity):
    receipt=path/'read.json'
    f=f.reset_index(drop=True)
    sign=hashlib.sha256(pd.util.hash_pandas_object(f,index=False).values.tobytes()).hexdigest()
    if not receipt.exists():
        ingest.D=path
        v,m=collect(f,path,parity)
        assert len(v)==f.nfit.sum()
        save_json(receipt,clean(dict(input=sign,**m)))
    m=read_summary(receipt)
    assert m['input']==sign and m['visits']==f.nfit.sum()
    verified(path/'cost.parquet',m['cost'])
    return m
def _lane(work, cores, lane):
    # One DuckDB scratch directory per reader. No shared connection after fork.
    import pyarrow
    # Restrict temporary writes independently in each child.
    class Limited(Catalogue):
        def __init__(self,p):
            super().__init__(p)
            self.db.execute("set max_temp_directory_size='256MiB'")
    ingest.Catalogue=Limited
    ingest.N=cores
    os.environ['NCPU']=str(cores)
    pyarrow.set_cpu_count(min(4,cores))
    pyarrow.set_io_thread_count(2)
    tmp=Path(os.environ['TMPDIR'])/str(lane)
    tmp.mkdir()
    os.environ['TMPDIR']=str(tmp)
    for path,a,probe in work:
        obtain(path,a,probe)
        trace('reader',lane,path.name,at())

def read_all(groups,paths,f):
    lanes=2 if N>=40 and len(groups)>1 else 1
    if lanes==1:return
    procs=[]
    for lane in range(lanes):
        work=[(paths[i],f[f.owner_cell.isin(groups[i])],i==0)
              for i in range(lane,len(groups),lanes) if not (paths[i]/'read.json').exists()]
        if work:
            p=get_context('fork').Process(target=_lane,args=(work,N//lanes-1,lane))
            p.start();procs.append(p)
    for p in procs:p.join()
    if any(p.exitcode!=0 for p in procs):
        raise RuntimeError('incomplete reader; recover signed panels only')
def network(dest,paths,probe,component=0,wide=False):
    # Only request missing knots. Include an ordered overlap with the prior network.
    def load(out):
        rec=read_summary(out/f'component_{component}.json')
        return tuple(np.load(verified(out/f'private_{component}_{name}.npy',sha),mmap_mode='r')
               for name,sha in zip(['keys','nodes','support'],rec['sha']+[rec['support']]))
    sets=[r.CACHE[component]] if component in r.CACHE else []
    for p in ([] if wide else sorted(ROOT.glob('[0-9]*/complete.json'))):
        if p.parent!=dest and (p.parent/f'component_{component}.json').is_file():
            assert digest(p.parent/f'component_{component}.json')==read_summary(p)['network']
            sets.append(load(p.parent))
    key=[]
    for d in paths:
        t=pd.read_parquet(verified(d/'visits.parquet',read_summary(d/'read.json')['panel']),columns=['gi0','ra_deg','dec_deg'])
        key.append(np.unique(np.concatenate([k for k,_ in grid.corners(t.ra_deg.values,t.dec_deg.values,t.gi0.to_numpy(int))])))
    keys=np.unique(np.concatenate(key))
    assert len(keys)>0
    out=np.zeros((len(keys),49,2),dtype='f4');sup=np.zeros((len(keys),4))
    got=np.zeros(len(keys),bool)
    def fill(s):
        k,z,u=s
        ix=np.minimum(len(k)-1,np.searchsorted(k,keys))
        use=k[ix]==keys
        shared=use&got
        if shared.any():
            np.testing.assert_allclose(out[shared],z[ix[shared]],atol=1e-5,rtol=1e-5)
            np.testing.assert_allclose(sup[shared],u[ix[shared]],atol=1e-6,rtol=1e-7)
        out[use]=z[ix[use]];sup[use]=u[ix[use]]
        got[use]=True
        return shared.sum()
    for s in sets:fill(s)
    cold=keys[~got];hit=got.sum()
    if probe:assert len(cold)
    ntest=0
    if len(cold):
        wanted=np.unique(np.r_[cold,keys[got][:32]])
        # component() forms KEYS using corners only once before full reference reconstruction.
        # Feed the exact pre-unioned request, not a new interpolation grid.
        gi=np.unique(wanted//grid.STRIDE)
        request=pd.DataFrame(dict(group=prod.CTX[1][component][1].to_numpy()[gi],gi0=gi,ra_deg=0.,dec_deg=0.))
        if not (dest/f'component_{component}.json').is_file():
            corners=grid.corners
            grid.D=dest
            try:
                grid.corners=lambda *args:[(wanted,None)]
                grid.component(component,request)
            finally:grid.corners=corners
        s=load(dest)
        np.testing.assert_array_equal(s[0],wanted)
        ntest=fill(s)
    assert got.all()
    r.CACHE[component]=(keys,out,sup)
    trace('network',len(keys),hit,len(cold),ntest)
    return dict(total=len(keys),hot=int(hit),cold=len(cold),overlap=int(ntest))
def chunk(x):
    v=V.iloc[x[0]:x[1]].reset_index(drop=True)
    center,y0,args,z,s,_,_,_=r.panels(v,False)
    y,t,c,j,n,p=args
    kind=v.kind.values
    early=v.survey.eq('SDSS').values
    assert np.array_equal(early,kind=='APO/r')
    ce=r.calibrate(c,j,kind,LAW)
    floors=np.array([LAW.get(b,(1.,50.))[1] for b in kind])
    floor=floors[:,None,None]**2*(j@j.transpose(0,2,1))
    night=v.night.astype(str).to_numpy(copy=True)
    night[early]=[w.rsplit(':',1)[0] for w in v.group[early].astype(str)]
    ids=v.physical_id.to_numpy()
    obs=v.detection_id.to_numpy()
    bounds=np.r_[0,np.flatnonzero(ids[1:]!=ids[:-1])+1,len(v)]
    records=[]
    for lo,hi in zip(bounds[:-1],bounds[1:]):
        a=slice(lo,hi);e=early[a]
        state,_,L,R,Q,H,model=fit4(y[a],t[a],c[a],j[a],n[a],p[a],e,center)
        div=model.weight[:,None,None]
        raw=(ce[a]-floor[a])/div
        L[0]=sandwich(H[:,e],raw[e]);L[1]=sandwich(H[:,~e],raw[~e]);L[2]=sandwich(H,floor[a]/div)
        cov=L.sum(0)
        np.linalg.cholesky(cov)
        amt=np.linalg.norm(H[[1,3]].transpose(1,0,2)@j[a],axis=(1,2))
        groups,ind=np.unique(night[a],return_inverse=True)
        amp=np.bincount(ind.ravel(),weights=amt)
        ok=s[a,0]>0
        records.append((ids[lo],*state,cov.ravel(),L.ravel(),R.astype('f4').ravel(),Q.ravel(),
          amp.max()/amp.sum(),amp.sum()**2/(amp@amp),np.ptp(t[a]),len(set(night[a][e])),len(set(night[a][~e])),
          ok[e].sum(),ok[~e].sum(),e.sum(),groups[amp.argmax()],model.weight.min(),
          hashlib.sha256('\n'.join(obs[a]).encode()).hexdigest(),model.chi2,
          np.max(s[a,3]),np.linalg.norm(z[a,0],axis=1).mean()))
    return pd.DataFrame(records,columns='physical_id ra dec E N cov parts response photo lever neff baseline runs nights active_s active_n early dom minweight member_sha chi2 largest mean_shift'.split())
def certify(g):
    assert g.physical_id.is_unique
    C=np.stack(g['cov']).reshape(-1,4,4)
    np.testing.assert_allclose(np.stack(g.parts).reshape(-1,5,4,4).sum(1),C,atol=1e-6,rtol=1e-7)
    np.testing.assert_allclose(C,C.transpose(0,2,1),atol=1e-6,rtol=1e-7)
    assert np.isfinite(C).all() and np.isfinite(g[['ra','dec','E','N','lever']]).all().all()
    assert np.isfinite(np.stack(g.response)).all()
    np.linalg.cholesky(C)
    assert np.array_equal(g.runs,g.sdss_runs) and (g.runs>0).all() and (g.nights>0).all()
    return C
def solve_piece(f,path,do_check):
    global V
    V=pd.read_parquet(path/'visits.parquet')
    assert V.detection_id.is_unique and not V.night.isna().any()
    assert V.physical_id.nunique()==len(f)
    starts=np.flatnonzero(~V.physical_id.duplicated())
    idx=np.r_[starts[np.r_[True,np.diff(starts//3500+np.arange(len(starts))//250)>0]],len(V)]
    with get_context('fork').Pool(N-2) as pool:
        g=pd.concat(pool.imap_unordered(chunk,list(zip(idx[:-1],idx[1:]))),ignore_index=True)
    g=f.merge(g,on='physical_id',validate='one_to_one')
    assert len(g)==len(f)
    C=certify(g)
    g['ve'],g['vn'],g['en']=C[:,1,1],C[:,3,3],C[:,1,3]
    g['rho']=g.en/np.sqrt(g.ve*g.vn)
    g['pmra']=g.E;g['pmdec']=g.N
    g['layer_b']=g.passes.eq(127)
    g['layer_c']=g.layer_b&g.r.ge(21)&g.r.lt(23)
    g['status']=np.select([g.active_s+g.active_n==g.nfit,g.active_s+g.active_n==0],['processed','no_local'],default='partial')
    g['group_warning']=g.reference_used|g.competition|g.lever.gt(.8)|g.status.ne('processed')
    g['error_available']=True
    g['actual_cell']=np.floor(g.ra%360).astype(int)+360*np.minimum(119,np.floor(60*(1+np.sin(np.radians(g.dec)))).astype(int))
    if do_check:
        ids=pd.concat([g.groupby([g.key_id.lt(0),g.runs.gt(1),g.status,g.pointlike]).head(3),g.nlargest(3,'nfit')]).physical_id
        sub=V[V.physical_id.isin(ids)]
        a,h,_,_=sample(sub,LAW,min(N-1,4))
        check_match(a,g)
        save_json(path/'test.json',dict(n=len(a),m=len(h)))
    stats=dict(visits=len(V),early=int(g.early.sum()),groups=int(V.group.nunique()),nights=int(V[V.survey=='NSC'].night.nunique()),
        scans=int(g.run.nunique()),exposures=int(V[V.survey=='NSC'].exposure_id.nunique()),origins=g.origin.nunique())
    del V;gc.collect()
    return g,stats
def check_match(a,g):
    t=g.set_index('physical_id').loc[a.physical_id]
    for col in 'ra dec E N cov parts response photo lever baseline runs nights active_s active_n'.split():
        tol=1e-5 if col=='response' else 1e-6
        np.testing.assert_allclose(np.stack(a[col]),np.stack(t[col]),atol=tol,rtol=1e-5 if col=='response' else 1e-7,err_msg=col)
    np.testing.assert_allclose(a.jE,t.pm_e,rtol=1e-7,atol=1e-6)
    np.testing.assert_allclose(a.jN,t.pm_n,rtol=1e-7,atol=1e-6)

def roll(g):
    return dict(n=len(g),b=int(g.layer_b.sum()),c=int(g.layer_c.sum()),single=int(g.runs.eq(1).sum()),
        amended=int(g.key_id.lt(0).sum()),boundary=int(g.edge.sum()),moved=int((g.actual_cell!=g.owner_cell).sum()),
        states=g.status.value_counts().to_dict(),max_n=int(g.nfit.max()),
        sky=[g.ra.min(),g.ra.max(),g.dec.min(),g.dec.max()])
def receipt(path,meta):
    a=pd.read_parquet(verified(U/meta['path'],meta['sha256']))
    certify(a)
    assert len(a)==meta['n'] and set(a.owner_cell)==set(meta['cells'])
    return a.physical_id
def publish():
    parts={};batches=[]
    for path in sorted(ROOT.glob('*/complete.json')):
        batch=read_summary(path)
        assert batch['anchors']==read('v227_plan')['anchors']
        assert not set(batch['parts']).intersection(parts)
        parts.update(batch['parts']);batches.append(batch)
    ids=set();cells=[]
    for a in parts.values():
        cells+=a['cells']
        assert digest(U/a['path'])==a['sha256']
    assert cells==list(order())[:len(cells)]
    release=dict(version='v2.27',scope='partial A with B,C nested',epoch=2015.5,units=['deg','mas/yr'],
        state=['East_mas','pmra','North_mas','pmdec'],method='v2.26 T W0 repeat',zero=[0,0],frame='galaxies',
        warnings=['local residuals','no absolute stellar group certification','conditional covariance'],
        dependency=read('v227_plan'),parent=digest(OUT/'parent.json'),parts=parts,
        batches={p.parent.name:digest(p) for p in sorted(ROOT.glob('*/complete.json'))},n=sum(q['n'] for q in parts.values()))
    layer={k:sum(p[k] for p in parts.values()) for k in ('n','b','c','single','visits','amended')}
    release.update(completed=layer,unprocessed=dict(A=262680024-layer['n'],B=73920227-layer['b'],C=23542832-layer['c']),
        next_offset=len(cells),ownership='parent J2015.5 equal area order; filter final positions within these rows',
        coverage='public/parent.json',dictionary='run/docs/catalogue_v227.md',reader='run/src/deep_pm/catalogue_v227.py',
        usage='Use public/score.json, groups.json and audit.json only with matching release digest. Known magnitude-dependent shifts. No subtraction.',
        recovery='Use part table and signed read.json, visits, component grids with the three parent anchors. Costs by allocation in ledger.json.',
        dispersion=['early centroid','late centroid','floor','synchronous reference + coefficients','photometry'])
    save_json(U/'release.json',clean(release))
    tmp=U/'new.sha256';tmp.write_text(digest(U/'release.json')+'\n');tmp.replace(U/'release.sha256')
    write('production',dict(signature=digest(U/'release.json'),n=release['n'],batches=[{k:v for k,v in b.items() if k not in ('allocation','origins')} for b in batches]))
    trace('signed',release['n'],len(parts),len(cells))
def main(lo,hi,probe=False):
    global LAW
    guard()
    assert read_summary(OUT/'split_cov.json')['passed']
    ROOT.mkdir(exist_ok=True)
    cells=list(order())[lo:hi]
    key=f'{lo:04d}'
    dest=ROOT/key
    if (dest/'complete.json').exists():
        rec=read_summary(dest/'complete.json')
        assert rec['cells']==cells
        for p in rec['parts'].values():receipt(dest,p)
        trace('resumed',key,at())
        publish();return
    prior=[i for p in sorted(ROOT.glob('*/complete.json')) for i in read_summary(p)['cells']]
    assert prior==list(order())[:lo] and len(cells)==hi-lo
    dest.mkdir(exist_ok=True)
    plan=dest/'planned.json'
    if plan.exists():assert read_summary(plan)['cells']==cells
    else:save_json(plan,dict(cells=cells,version=digest(R/'v227_plan.json')))
    ticks={'start':at()}
    r.base()
    LAW=read('v226_error')['law']
    f=catalogue_rows(cells)
    assert len(f) and f.physical_id.is_unique
    trace('targets',len(f),f.nfit.sum(),f.origin.nunique(),at())
    ticks['roster']=at()
    sizes=f.groupby('owner_cell').nfit.sum()
    groups=[];live=[];n=0
    for i in cells:
        if i not in sizes:continue
        if n+sizes[i]>2700000 and live:
            groups.append(live);live=[];n=0
        live.append(i);n+=sizes[i]
    if live:groups.append(live)
    paths=[];sources=[];size=0
    for i,cs in enumerate(groups):
        path=dest/str(i);path.mkdir(exist_ok=True);paths.append(path)
    read_all(groups,paths,f)
    for i,(cs,path) in enumerate(zip(groups,paths)):
        a=f[f.owner_cell.isin(cs)]
        m=obtain(path,a,i==0)
        sources.append(digest(path/'read.json'));size+=m['bytes']
        trace('read',i,m['visits'],at())
    ticks['raw']=at()
    knots=network(dest,paths,probe)
    ticks['grid']=at()
    bind=dest/'component_0.json'
    parts={}
    for i,(path,cs) in enumerate(zip(paths,groups)):
        s=clock()
        file=path/'catalogue.parquet'
        sign=path/'part.json'
        if sign.exists():
            m=read_summary(sign)
            assert m['input']==sources[i]
            receipt(dest,m)
        else:
            a=f[f.owner_cell.isin(cs)]
            g,stats=solve_piece(a,path,i==0 or probe)
            trace('fit',i,len(g),at())
            m=dict(path=str(file.relative_to(U)),input=sources[i],cells=cs,sha256=pack(g,file),**roll(g),**stats)
            m['fit_write']=clock()-s
            m['bytes']=file.stat().st_size
            ids=receipt(dest,m)
            assert set(ids)==set(a.physical_id)
            m['readback']=clock()-s-m['fit_write']
            save_json(sign,clean(m))
            del g
        parts[key+'-'+str(i)]=m
    ticks['write']=at()
    batch=dict(parts=parts,cells=cells,n=len(f),visits=int(f.nfit.sum()),knots=knots,read=size,
        sources=f.origin.nunique(),early_scans=f.run.nunique(),network=digest(bind) if bind.exists() else None,
        parent=digest(OUT/'parent.json'),allocation=os.environ['SLURM_JOB_ID'],times=ticks,anchors=read('v227_plan')['anchors'],
        code={p.name:digest(p) for p in [Path(__file__),Path(r.__file__),Path(ingest.__file__),Path(grid.__file__)]},
        W=digest(P/'error.json'),legacy=digest(D/'T_positions.json'))
    save_json(dest/'complete.json',clean(batch))
    publish()
if __name__=='__main__':
    edges=list(map(int,sys.argv[1:]))
    for start,end in zip(edges,edges[1:]):
        START=clock()
        main(start,end)
        gc.collect()
