"""Local J with production galaxy photometry versus a matched G, plus nested support."""
from .stellar_intake_v215 import O,B,V,BASE,pd,np,os,read_summary,save_json,digest,Path
from .stellar_graph_v214 import (kernels,prod,Effects,connected,ProcessPoolExecutor,
    get_context,clean,add_cross)
from .closure_reference_v210 import sky_basis,forward_jacobian,exposure_table
import duckdb

def peel(f):
    while len(f):
        a=f[f.groupby('sid').group.transform('nunique')>=2]
        b=a[a.groupby('group').sid.transform('nunique')>=5]
        if len(b)==len(f):break
        f=b
    return f

def design(ra,dec,gi,zen,center):
    valid=np.isfinite(gi)
    d=np.zeros((len(gi),2))
    a,b=ra[valid],dec[valid]
    z=np.einsum('nij,nj->ni',sky_basis(a,b),zen[valid])
    w=np.divide(gi[valid]-.7,z[:,0],out=np.zeros(len(z)),where=z[:,0]>.2)
    d[valid]=np.einsum('nij,nj->ni',forward_jacobian(a,b,center),z[:,1:]*w[:,None])
    return d

def basis(f):
    """Recover the actual J reference operator. No surrogate target PSF photometry."""
    exp=exposure_table(B/'v2.10')
    folders=read_summary(B/'v2.7/main-production/adopted_reference.json')['components']
    evidence=[]
    for k,i in f.groupby('component').groups.items():
        path=B/folders[k]['folder']
        dest=B/f'v2.12/production/reference/component-{k:04d}'
        assert digest(path/'private_numeric_binding.json')==read_summary(dest/'private_numeric_binding.json')['dependencies']['source']
        phot=B/f'v2.10/active/{k}/sources.parquet'
        assert digest(phot)==read_summary(B/f'v2.10/response_{k}.json')['ticket']['sources']
        ref=f.loc[i,'physical_id'].str.slice(4)
        with duckdb.connect() as db:
            db.execute('set threads=24')
            db.register('wanted',pd.DataFrame({'wanted_key':ref.unique()}))
            t=db.execute("""SELECT CAST(reference AS VARCHAR) AS selected_key, rid, gi, ra, dec
                  FROM (SELECT reference,rid FROM read_parquet(?) SEMI JOIN wanted
                         ON CAST(reference AS VARCHAR)=wanted.wanted_key)
                  LEFT JOIN read_parquet(?) USING(rid)""",[str(path/'private_reference_index.parquet'),str(phot)]).df()
        u=t.set_index('selected_key',verify_integrity=True).reindex(ref)
        assert u.rid.notna().all()
        e=exp.reindex(f.loc[i,'group'])
        m=prod.CTX[1][k]
        d=design(u.ra.to_numpy(float),u.dec.to_numpy(float),u.gi.to_numpy(float),
                 e[['zx','zy','zz']].fillna(0.).to_numpy(),m[0])
        f.loc[i,['jx0','jy0']]=d
        f.loc[i,'jkind']=e.kind.to_numpy()
        ptr,groups,x=[np.load(path/(s+'.npy'),mmap_mode='r') for s in ('ptr','groups','values')]
        y=np.load(dest/'values.npy',mmap_mode='r')
        theta={q[0]:v for q,v in zip(prod.CTX[2]['terms'],prod.CTX[2]['coefficient']) if q[2]=='galaxy'}
        coef=e.kind.map(theta).fillna(0.).to_numpy()
        sel=np.flatnonzero((d!=0).any(1)&(coef!=0))
        sample=sel[np.linspace(0,len(sel)-1,min(96,len(sel)),dtype=int)]
        errors=[]
        for j in sample:
            rid=int(u.rid.iat[j])
            lo,hi=ptr[rid:rid+2]
            group=int(f.at[i[j],'gi0'])
            ix=lo+np.searchsorted(groups[lo:hi],group)
            assert ix<hi and groups[ix]==group
            errors.append(np.max(np.abs(x[ix]-y[ix]-coef[j]*d[j])))
        assert max(errors,default=0)<1e-5
        evidence.append(dict(component=k,checked=len(errors),changed=len(sel),max_mas=max(errors,default=None)))
        print('operator',evidence[-1],flush=True)
    return evidence

class Original:
    def __call__(self,f,corr,noise):
        m=prod.CTX[2]
        for i,(kind,term,role) in enumerate(m['terms']):
            if role!='galaxy':continue
            a=f.jkind.eq(kind).to_numpy()
            d=f.loc[a,['jx0','jy0']].to_numpy()
            corr[a,0]=d*m['coefficient'][i]
            if noise is not None:noise[a]=d[:,None,:]*np.asarray(m['reference_shift'])[None,:,i,None]
    def finish(self,*args):pass

def piece(task):
    label,modes=task
    path=TMP/(str(label)+modes+'.parquet')
    note=path.with_suffix('.json')
    if note.exists():
        r=read_summary(note)
        assert r['sign']==SIGN and r['sha']==digest(path)
        return r['stats']
    t=F.iloc[INDEX[label]].reset_index(drop=True)
    x=pd.DataFrame(index=pd.Index(sorted(t.group.unique())))
    if 'L' in modes:x['conn']=label
    meta={}
    for mode in modes:
        f=t
        if mode=='P':
            f=peel(t[pd.util.hash_pandas_object(t.physical_id,index=False)%4==0])
            if not len(f):continue
        names=pd.Index(sorted(f.group.unique()))
        k=f.component.iloc[0]
        ix=prod.CTX[1][k][1].get_indexer(names)
        assert ix.min()>=0 and f.component.nunique()==1
        js=prod.CTX[1][k][2][ix]-prod.CTX[-1][k][2][ix]
        effects=Effects(CFG['gamma'],False) if mode=='G' else Original()
        kernel=None
        if len(f)>350000 and len(names)>900:
            from .stellar_cg_v214 import compile_local
            kernel=compile_local()
        print('start',label,mode,len(f),len(names),flush=True)
        y,v,meta[mode]=kernels.solve(f,names,names.get_indexer(f.group),'G',
            CFG['terms'] if mode=='G' else {},draws=mode!='P',extra=effects,fixed_updates=6,matrix_free=kernel)
        x[mode+'last']=pd.Series(effects.last_update,index=names)
        links=connected(f,names)
        for p in links.unique():
            a=links.eq(p).to_numpy()
            b=a&names.str.startswith('NSC:')
            if not b.any():b=a
            y[a]-=np.median(y[b]-js[b],axis=0)
            v[a]-=np.median(v[b],axis=0)
        assert np.isfinite(v).all()
        x[[mode+'x',mode+'y']]=pd.DataFrame(y,index=names)
        if mode!='P':x[mode+'draw']=list(v.reshape(len(y),-1))
        else:x['quarter']=links.astype(str).radd(str(label)+'-')
    x.to_parquet(path)
    save_json(note,clean(dict(sign=SIGN,sha=digest(path),stats=meta)))
    print('graph',label,len(t),len(x),flush=True)
    return meta

def run():
    global F,INDEX,TMP,SIGN,CFG
    assert os.getenv('SLURM_JOB_ID') and digest(B/'v2.12/release.json')==BASE
    kernels.ND=48
    prod.setup(B)
    src=O/'expanded/private_join.parquet'
    code=digest(Path(__file__))
    assert digest(src)==read_summary(O/'intake.json')['sha']
    CFG=read_summary(V/'terms.json')
    assert CFG==read_summary(Path('results/summary/v214_terms.json'))
    SIGN=[digest(src),digest(V/'terms.json'),code,digest(Path(kernels.__file__)),BASE]
    TMP=O/('network-'+code[:10])
    TMP.mkdir(exist_ok=True)
    columns=('sample sid physical_id kind group component prole gi0 sigma_east_mas sigma_north_mas '
             'a0 a1 a2 a3 cx cy dxe dxn mag z ze zn obs_gi').split()
    columns+=[p+b for p in ['B','v'] for b in ['u','g','r','i','z','Y','VR']]
    f=pd.read_parquet(src,columns=columns,filters=[('sample','==','ref')])
    before=len(f)
    F=peel(f).reset_index(drop=True)
    del f
    add_cross(F)
    F['prole']='galaxy'
    names=pd.Index(sorted(F.group.unique()))
    F['conn']=F.group.map(connected(F,names))
    INDEX=F.groupby('conn').indices
    labels=sorted(INDEX,key=lambda k:-len(INDEX[k]))
    print('sizes',len(names),len(F),len(labels),[len(INDEX[k]) for k in labels[:6]],flush=True)
    checks=basis(F)
    assert sum(c['checked'] for c in checks)>0
    tasks=[(i,m) for i in labels for m in (['L','G','P'] if len(INDEX[i])>350000 else ['LGP'])]
    os.environ['DPM_CG_THREADS']=str(max(3,min(20,100//max(1,len(tasks)-len(labels)))))
    with ProcessPoolExecutor(16,mp_context=get_context('fork')) as pool:
        meta=list(pool.map(piece,tasks))
    table=pd.concat([pd.concat([pd.read_parquet(TMP/(str(i)+m+'.parquet'))
                           for l,m in tasks if l==i],axis=1) for i in labels])
    if 'quarter' not in table:table['quarter']=None
    assert table.index.is_unique and len(table)==len(names)
    path=O/'private_network.parquet'
    table.to_parquet(path)
    summary={}
    for m in 'LGP':
        a=[x[m] for x in meta if m in x]
        if a:summary[m]=dict(counts={k:sum(z[k] for z in a) for k in ['visits','sources','groups','components','unresolved']},
                             max_last_mas=max(z['final_step_mas'] for z in a))
    print(summary,flush=True)
    save_json(O/'network.json',clean(dict(sign=SIGN,sha=digest(path),before=before,checks=checks,network=summary)))
if __name__=='__main__':run()
