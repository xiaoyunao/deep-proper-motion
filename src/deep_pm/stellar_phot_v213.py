"""Construct fixed native photometry, projected states and reference/validation roles."""
from .stellar_data_v213 import (B,W,BASE,Path,os,ID,D)
from .stellar_data_v213 import (pd,np,prod,digest,read_summary,save_json,key,geometry,SDSS,
    ProcessPoolExecutor,get_context,physical_row,fits,FIELDS,ERRORS,CORR,sky_basis,MAS_PER_RADIAN)
from .unified_selection_v27 import photoobj_path
from .astrometry import project,years
from .coordinate_metric import forward_jacobian
from .unified_model_v212 import support,design
from astropy.coordinates import get_body_barycentric
from astropy.time import Time

CACHE=W/'native'
A=['B'+x for x in ['u','g','r','i','z','Y','VR']]
GP=['G'+str(i) for i in range(10)]

def sky(f):
    """A common whitened five-coordinate draw per DR3 star in local east/north."""
    dt=years(f.observation_time)-f.REF_EPOCH.to_numpy()
    mj,idx=np.unique(f.observation_time.to_numpy(),return_inverse=True)
    earth=get_body_barycentric('earth',Time(mj,scale='tt',format='mjd')).xyz.to_value('au').T[idx]
    basis=sky_basis(f.RA,f.DEC)
    P=np.zeros((len(f),2,5))
    P[:,0,0]=P[:,1,1]=1.
    P[:,:,2]=-np.einsum('nij,nj->ni',basis[:,1:],earth)
    P[:,0,3]=P[:,1,4]=dt
    R=np.tile(np.eye(5),(len(f),1,1))
    for i,j,col in CORR:R[:,i,j]=R[:,j,i]=f[col]
    a=(P*f[ERRORS].to_numpy()[:,None,:])@np.linalg.cholesky(R)
    shift=(P[:,:,2:]@f[FIELDS[2:]].to_numpy()[:,:,None])[:,:,0]
    u=basis[:,0]+np.einsum('nji,nj->ni',basis[:,1:],shift)/MAS_PER_RADIAN
    ra=np.degrees(np.arctan2(u[:,1],u[:,0]))%360
    dec=np.degrees(np.arctan2(u[:,2],np.hypot(*u[:,:2].T)))
    return a,ra,dec

def early_photo(f):
    h=f.loc[f.survey.eq('SDSS')]
    columns=[x+b for x in ['m','e'] for b in 'gri']
    z=pd.DataFrame(np.nan,index=h.index,columns=columns+['gi','var_gi'])
    if not len(h):return z
    pars=pd.DataFrame([physical_row(x) for x in h.detection_id],columns=['a','b','c','d'],index=h.index)
    for (run,cam,field),p in pars.groupby(['a','b','c']):
        path=photoobj_path(SDSS,(run,301,cam,field))
        if not path.exists():continue
        with fits.open(path,memmap=True) as hd:
            data=hd[1].data
            idx=pd.Index(np.asarray(data['ID'],int)).get_indexer(p.d)
            assert min(idx)>=0
            m,e=[np.array(data[k][idx,1:4],float) for k in ['PSFMAG','PSFMAGERR']]
            good=((m>10)&(m<35)&(e>0)&(e<2)).all(1)
            z.loc[p.index[good],['gi','var_gi']]=np.column_stack((m[:,0]-m[:,2],e[:,0]**2+e[:,2]**2))[good]
            galaxy=h.loc[p.index,'sample'].isin(['ref','held']).to_numpy()
            for d,k in [(m,'MODELMAG'),(e,'MODELMAGERR')]:
                d[galaxy]=data[k][idx[galaxy],1:4]
            z.loc[p.index,columns]=np.c_[m,e]
    return z

def native_photo(f):
    sd=f.survey.eq('SDSS')
    t=early_photo(f)
    # J uses only eligible r astrometric visits.
    t.loc[~f.member.reindex(t.index),['gi','var_gi']]=np.nan
    q=t.groupby(f.loc[t.index,ID]).var_gi.agg(['count','sum'])
    n=q['count']
    f['p22']=f[ID].map(q['sum']*np.where(n>2,np.pi/2,1)/n.where(n>0)**2)
    c=t.groupby(f.loc[t.index,ID]).gi.median()
    f['obs_gi']=f[ID].map(c)
    f['inst']=f.instrument.astype(str).where(~sd,'APO')
    cols=[ID,'inst']
    frames=[]
    for b in 'gri':
        frames.append(f.loc[t.index,cols].assign(band=b,mag=t['m'+b],err=t['e'+b]))
    ns=f[~sd & ((f.quality_flags.fillna(255).astype(int)&252)==0)]
    frames.append(ns[cols+['band','magnitude','magnitude_error']].rename(columns={'magnitude':'mag','magnitude_error':'err'}))
    x=pd.concat(frames)
    x=x[x.mag.between(10,35)&(x.err>0)&(x.err<=.3)].copy()
    x['v']=x.err**2
    keys=cols+['band']
    x['diff']=abs(x.mag-x.groupby(keys).mag.transform('median'))
    z=x.groupby(keys).agg(B=('mag','median'),n=('mag','size'),v=('v','sum'),s=('diff','median'))
    z['v']=np.maximum(z.v/z.n**2,(1.4826*z.s)**2/z.n)*np.where(z.n>2,np.pi/2,1.)
    z=z.unstack('band')
    z.columns=[''.join(k) for k in z.columns]
    x=f[f.member].join(z,on=cols).copy()
    for b in A:
        for k in 'Bnvs':
            if k+b[1:] not in x:x[k+b[1:]]=np.nan
    return x

REF_DIVISOR=8

def one(n):
    p=D/(n+'.parquet')
    a=CACHE/p.name
    if a.exists() and a.with_suffix('.json').exists():
        assert digest(a)==read_summary(a.with_suffix('.json'))['sha']
        return
    assert digest(p)==read_summary(p.with_suffix('.json'))['sha']
    f=pd.read_parquet(p,use_threads=False)
    mask=f['sample'].eq('ref')
    f=f.loc[~mask|(pd.util.hash_pandas_object(f[ID],index=False)%REF_DIVISOR==0)].reset_index(drop=True)
    ga=f['sample'].eq('Gaia')
    f.loc[ga,'sample']=f.loc[ga,'gid'].map(roles)
    f=f[f['sample'].notna()].copy()
    f.quality_flags=pd.to_numeric(f.quality_flags,errors='coerce')
    groups,adopted,jmodel,geo,models=prod.CTX
    f=native_photo(f)
    f=f[(~f['sample'].isin(['held','ref']))|(f[ID].map(f[ID].value_counts())>=2)].copy()
    f.detector_id=f.detector_id.astype(str).str.replace(r'\.0$','',regex=True)
    from .production_targets_v27 import physical_groups
    f=f[physical_groups(f,groups)[2]>=0]
    f=geometry(f,groups,models)
    f=support(f)
    f.loc[f['sample'].isin(['ref','held']),'pointlike']=False
    f[GP+['dxe','dxn','maxgaia','px','mue','mun']]=0.
    for k,g in f.groupby('component'):
        ii=g.index
        m=models[k]
        jac=forward_jacobian(g.ra_deg,g.dec_deg,m[0])
        f.loc[ii,['a0','a1','a2','a3']]=jac.reshape(-1,4)
        gi=g.gi0.to_numpy()
        f.loc[ii,['jx','jy']]=g[['cx','cy']].to_numpy()-(adopted[k][2][gi]-m[2][gi])-np.einsum('nij,nj->ni',jac,design(g,jmodel['terms'])@np.array(jmodel['coefficient']))
        h=g[g.gid.fillna('').ne('')].join(truth,on='gid')
        if len(h):
            P,ra,dec=sky(h)
            f.loc[h.index,GP]=P.reshape(-1,10)
            f.loc[h.index,['dxe','dxn']]=project(ra,dec,m[0])
            f.loc[h.index,'maxgaia']=np.linalg.norm(P,axis=2).max(1)
            f.loc[h.index,['px','mue','mun']]=h[['PARALLAX','PMRA','PMDEC']].to_numpy()
    f['skyfold']=key('sky:'+n)%5
    f['nightfold']=f.night.map({x:key('night:'+str(x))%5 for x in f.night.unique()})
    f.to_parquet(a.with_suffix('.part'),index=False,compression='zstd')
    a.with_suffix('.part').replace(a)
    save_json(a.with_suffix('.json'),dict(sha=digest(a),archive=digest(p),worker=digest(Path(__file__))))

def run():
    global truth,roles
    assert digest(B/'v2.12/release.json')==BASE
    prod.setup(B)
    CACHE.mkdir(exist_ok=True)
    truth=pd.read_parquet(W/'private_truth.parquet')
    g=truth
    sel=(g.DUPLICATED_SOURCE==0)&(g.NON_SINGLE_STAR==0)&(g.IPD_FRAC_MULTI_PEAK<=2)&(g.RUWE<1.4)&(g.VISIBILITY_PERIODS_USED>=9)&(g.PARALLAX.abs()<15)&(np.hypot(g.PMRA,g.PMDEC)<500)&(g.ASTROMETRIC_EXCESS_NOISE_SIG<5)
    roles={i:('train' if j<4 else 'anchor' if j<7 else 'dev' if j==7 else 'test') for i,j in ((i,key('dr213:'+i)%10) for i in truth.index[sel])}
    print('truth',len(truth),len(roles),flush=True)
    with ProcessPoolExecutor(32,mp_context=get_context('fork')) as pool:
        for i,_ in enumerate(pool.map(one,read_summary(W/'private_selection.json')['entries'])):
            if i%20==0:print('photo',i,flush=True)

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run()
