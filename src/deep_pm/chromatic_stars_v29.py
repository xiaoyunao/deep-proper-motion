"""Bright DR3 consistency control. No Gaia astrometry enters the ground estimator."""
import os
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from bisect import bisect_left
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from astropy.io import fits
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from .astrometry import years,unproject,MAS_PER_RADIAN
from .coordinate_metric import sky_basis
from .chromatic_visits_v29 import key,geometry,native,SDSS
from .chromatic_model_v29 import features
from .sdss_colour_cov_v26 import measured_colours
from .production_targets_v27 import context
from .io import read_summary,save_json,digest

SHARED=None
FIELDS=['RA','DEC','PARALLAX','PMRA','PMDEC']
ERRORS=[c+'_ERROR' for c in FIELDS]
CORR=[(i,j,FIELDS[i]+'_'+FIELDS[j]+'_CORR') for i in range(5) for j in range(i+1,5)]

def propagate(f):
    """Tangent offsets from catalogue epoch to TT date, with barycentric parallax."""
    dt=years(f.observation_time)-f.REF_EPOCH.to_numpy()
    earth=get_body_barycentric('earth',Time(f.observation_time.to_numpy(),scale='tt',format='mjd')).xyz.to_value('au').T
    basis=sky_basis(f.RA,f.DEC)
    factors=-np.einsum('nij,nj->ni',basis[:,1:],earth)
    P=np.zeros((len(f),2,5))
    P[:,0,0]=P[:,1,1]=1
    P[:,:,2]=factors
    P[:,0,3]=P[:,1,4]=dt
    R=np.tile(np.eye(5),(len(f),1,1))
    for i,j,col in CORR:
        R[:,i,j]=R[:,j,i]=f[col]
    u=P*f[ERRORS].to_numpy()[:,None,:]
    cov=u@R@u.transpose(0,2,1)
    shift=(P[:,:,2:]@f[FIELDS[2:]].to_numpy()[:,:,None])[:,:,0]
    return shift,cov,basis

def lookup(task):
    path,target=task
    with fits.open(path,memmap=True) as h:
        tab=h[1].data
        idx=pd.Index(np.asarray(tab['SOURCE_ID'],dtype='int64')).get_indexer(target)
        if np.any(idx<0):
            raise ValueError('DR3 ID absent')
        return pd.DataFrame({c:np.asarray(tab[c][idx],float) for c in
                   FIELDS+ERRORS+['REF_EPOCH']+[v[2] for v in CORR]},index=target)

def match(e):
    b,groups,models=SHARED
    source=Path(e['source'])
    cat=source/'validation/gaia.csv'
    if not cat.is_file():
        return None
    rec=read_summary(source/'run_manifest.json')
    tags={n:h for steps in rec['stages'].values() if steps[-1]['state']=='completed' for n,h in steps[-1]['outputs'].items()}
    if not tags.get('validation/gaia.csv'):
        return None
    assert digest(cat)==tags['validation/gaia.csv']
    g=pd.read_csv(cat,dtype={'source_id':'int64'},low_memory=False)
    g=g.loc[g.phot_g_mean_mag.between(16,19.5)&(g.ruwe<1.2)&(g.pmra_error<1)&(g.pmdec_error<1)&
            (g.parallax.abs()<10)&(g.astrometric_params_solved==31)].dropna(subset=['ra','dec','pmra','pmdec'])
    path=b/'v2.7/main-production/origins'/(e['core']+'.parquet')
    assert digest(path)==read_summary(path.with_suffix('.json'))[path.name]
    f=pd.read_parquet(path,columns=['physical_id','ra_deg','dec_deg','fit_ids','mode','r'])
    f=f.loc[f['mode'].str.startswith('joint',na=False)&f.r.between(15,20)]
    if min(len(f),len(g))<2:
        return None
    x=sky_basis(g.ra,g.dec)
    pos=x[:,0]-.5*np.einsum('nij,ni->nj',x[:,1:],g[['pmra','pmdec']].to_numpy())/MAS_PER_RADIAN
    y=sky_basis(f.ra_deg,f.dec_deg)[:,0]
    d,i=cKDTree(pos).query(y,k=2)
    back=cKDTree(y).query(pos)[1]
    ok=(d[:,0]*MAS_PER_RADIAN<300)&(d[:,1]*MAS_PER_RADIAN>1000)&(back[i[:,0]]==np.arange(len(y)))
    f=f.loc[ok].copy()
    f['source_id']=g.source_id.to_numpy()[i[ok,0]]
    f=f.sort_values('source_id').head(200)
    if f.empty:
        return None
    keys=f[['physical_id','fit_ids','r','source_id']].explode('fit_ids').rename(columns={'fit_ids':'detection_id'})
    t=native(source,e,set(keys.detection_id)).merge(keys,on='detection_id',validate='one_to_one')
    assert len(t)==len(keys)
    t=t.join(measured_colours(t.detection_id[t.survey=='SDSS'],SDSS),on='detection_id')
    t['origin']=e['core']
    return geometry(t,groups,models)

def run(b):
    global SHARED
    root=b/'v2.9'
    registry=read_summary(b/'v2.4/joint/registration/private_full_coordinate_plan.json')['cores']
    selected=set(read_summary(root/'private_visit_design.json')['origins'])
    picked=sorted([e for e in registry if e['core'] in selected],key=lambda e:key('bright:'+e['core']))[:40]
    groups,models,ver,_=context(b)
    SHARED=b,groups,models
    with ProcessPoolExecutor(max_workers=14) as pool:
        raw=pd.concat(pool.map(match,picked),ignore_index=True)
    raw=raw.loc[raw.groupby('source_id').origin.transform('nunique')==1].copy()
    ids=pd.Index(raw.source_id.unique())
    folder=Path('/global/cfs/cdirs/cosmo/data/gaia/dr3/fits')
    paths=sorted(folder.glob('GaiaSource_*.fits'))
    end=[int(p.stem.split('-')[-1]) for p in paths]
    index=np.array([bisect_left(end,x) for x in ids.to_numpy()>>43])
    files=[(paths[i],ids[index==i]) for i in np.unique(index)]
    print('bright support',len(ids),len(files),flush=True)
    with ProcessPoolExecutor(max_workers=12) as pool:
        truth=pd.concat(pool.map(lookup,files))
    f=features(raw.join(truth,on='source_id'))
    shift,cov,basis=propagate(f)
    direction=np.zeros((len(f),3))
    for k,ii in f.groupby('component').indices.items():
        p=unproject(f[['cx','cy']].to_numpy()[ii],models[k][0])
        direction[ii]=sky_basis(p[:,0],p[:,1])[:,0]
    f[['east','north']]=np.einsum('nij,nj->ni',basis[:,1:],direction)*MAS_PER_RADIAN-shift
    f[['gee','gen','gnn']]=cov[:,[0,0,1],[0,1,1]]
    if not np.isfinite(cov).all() or np.linalg.eigvalsh(cov).min()<=0:
        raise ValueError('Invalid propagated Gaia covariance')
    f['sample']='DR3'
    f['role']='transfer'
    out=root/'private_dr3.parquet'
    f.to_parquet(out,index=False)
    save_json(root/'dr3.json',dict(sha=digest(out),reference=ver,files=len(files),origins=len(picked),
       visits=len(f),stars=len(ids),supported=f.loc[f.supported].source_id.nunique(),
       propagated_se_mas=np.percentile(np.sqrt(f[['gee','gnn']].to_numpy()),[16,50,84],axis=0),
       scope='First-order 5-parameter Gaia DR3 propagation with geocentric barycentric parallax. Upstream NSC DR2 shares the Gaia frame.'))

if __name__=='__main__':
    assert os.environ.get('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
