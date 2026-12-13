"""One signed narrow C0 visit sample, immutable membership and prospective roles."""
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from hashlib import sha256
from io import BufferedReader
import numpy as np
import pandas as pd

from .astrometry import project
from .coordinate_metric import forward_jacobian
from .color_design_v26 import observing_geometry
from .io import digest, read_summary, save_json
from .production_targets_v27 import context, physical_groups, DETECTION_COLUMNS
from .production_science_v27 import gps_registration
from .sdss_colour_cov_v26 import measured_colours
from .unified_selection_v27 import observing_night
from .unified_trial_v27 import raw_errors, CheckedInput

SDSS=Path('/global/cfs/cdirs/cosmo/data/sdss/dr17/eboss')
COMMON=None

def key(name):
    return int(sha256(('v29:'+str(name)).encode()).hexdigest(),16)

def role(name):
    n=key(name)%10
    return 'train' if n<5 else 'dev' if n<7 else 'final'

def selection(b,entries):
    paired=b/'v2.7/paired/shards'
    stripe={p.stem for p in (b/'v2.5/private_s82_exit').glob('*.parquet')}
    gps={e['core'] for e in gps_registration(b,entries)[2]}
    sets=[[],[],[],[]]
    for e in entries:
        name=e['core']
        i=0 if (paired/(name+'.parquet')).exists() else 1 if name in stripe else 2 if name in gps else 3
        sets[i].append(e)
    chosen=[]
    for group,n in zip(sets,[len(entries),240,240,1200]):
        chosen.extend(sorted(group,key=lambda e:key(e['core']))[:n])
    return chosen

def sample_labels(b):
    root=b/'v2.8/adoption/science'
    q=pd.read_parquet(root/'private_spectra.parquet',columns=['external','q','reference_r'])
    q=q.rename(columns={'external':'physical_id','reference_r':'refmag'})
    q['sample']='QSO'
    rows=[q]
    for title,mag in [('HLC','r'),('GPS1+','rmag')]:
        a=pd.read_parquet(root/('private_'+title+'.parquet'),columns=['ground_id','matched',mag])
        a=a.loc[a.matched].rename(columns={'ground_id':'physical_id',mag:'refmag'})
        a['sample']=title
        rows.append(a[['physical_id','sample','refmag']])
    return pd.concat(rows,ignore_index=True).dropna(subset=['physical_id']).drop_duplicates('physical_id').set_index('physical_id')

def native(src,e,ids,*,indexed=False):
    marker=src/'run_manifest.json'
    if digest(marker)!=e['source_receipt_sha256']:
        raise ValueError('Changed receipt')
    outputs={k:v for h in read_summary(marker)['stages'].values() if h[-1]['state']=='completed'
             for k,v in h[-1]['outputs'].items()}
    data=CheckedInput(src/'detections.csv')
    cols=set(DETECTION_COLUMNS)|{'x','y','fwhm','airmass','color','psf_ri'}
    # Avoid rebuilding the same multi-million-element hash table per CSV chunk.
    def keep(col):
        return col.map(ids.__contains__) if indexed else col.isin(ids)
    with BufferedReader(data,buffer_size=1024**2) as stream:
        parts=[d.loc[keep(d.detection_id)].copy() for d in pd.read_csv(stream,
               usecols=lambda c:c in cols,dtype={'exposure_id':str,'detector_id':str},
               chunksize=125000,low_memory=False)]
    if data.hash.hexdigest()!=outputs['detections.csv']:
        raise ValueError('Changed member data')
    f=pd.concat(parts,ignore_index=True)
    raw_errors(f,src)
    return f

def geometry(f,groups,models):
    f['night']=observing_night(f)
    f['group'],_,f['component'],f['gi0']=physical_groups(f,groups)
    if not (f.component.ge(0)&f.time_scale.eq('TT')).all():
        raise ValueError('Uncalibrated epoch')
    out=[]
    for k,g in f.groupby('component'):
        g=g.reset_index(drop=True)
        m=models[k]
        zero=m[2][g.gi0.to_numpy()]
        xy=project(g.ra_deg,g.dec_deg,m[0])-zero
        jac=forward_jacobian(g.ra_deg,g.dec_deg,m[0])
        kinds,z,am,_=observing_geometry(g,m[0])
        g['kind']=kinds
        g['sec_z']=am
        g[['ze','zn']]=np.linalg.solve(jac,z[:,:,None])[:,:,0]
        g[['cx','cy']]=xy
        g[['zero_x','zero_y']]=zero
        g['cell']=(np.floor(g.ra_deg%360/30)*10+np.floor((90+g.dec_deg)/20)).astype(int)
        g['shape']=np.where(g.survey.eq('SDSS'),
           np.select([g.morphology.eq(3),g.morphology.eq(6)],['extended','point'],'other'),
           np.select([g.morphology.between(0,.2),g.morphology.between(.8,1)],['extended','point'],'other'))
        out.append(g)
    return pd.concat(out,ignore_index=True)

def one(e):
    b,labels,groups,models,signature,*scope=COMMON
    name=e['core']
    dest=(scope[0] if scope else b/'v2.9/visits')/(name+'.parquet')
    receipt=dest.with_suffix('.json')
    origin=b/'v2.7/main-production/origins'/dest.name
    identity=read_summary(origin.with_suffix('.json'))[origin.name]
    if receipt.exists():
        t=read_summary(receipt)
        if t['input']==identity and t['signature']==signature and digest(dest)==t['sha']:
            return t
        raise ValueError('Visit dependency changed')
    if digest(origin)!=identity:
        raise ValueError('Changed member origin '+name)
    a=pd.read_parquet(origin,columns=['physical_id','fit_ids','pm_e','pm_n','r','magnitude_error_median',
                    'mode','dominant_group','maximum_group_leverage','span_years','reference_model_sha'])
    ix=labels.index.get_indexer(a.physical_id)
    eligible=a['mode'].isin(['joint_multi_epoch','joint_two_epoch','nsc_only','sdss_only']) if len(scope)>1 and scope[1] else a['mode'].str.startswith('joint',na=False)
    a=a.loc[(ix>=0)&eligible].copy()
    a=a.join(labels,on='physical_id')
    a=a.loc[a['sample'].eq('QSO')|a.physical_id.map(key).groupby(a['sample']).rank(method='first').le(40)]
    a['role']=[role(x) if sample=='QSO' else 'transfer' for x,sample in zip(a.physical_id,a['sample'])]
    if len(a):
        keys=a.explode('fit_ids').rename(columns={'fit_ids':'detection_id'})
        f=native(Path(e['source']),e,set(keys.detection_id))
        f=keys.merge(f,on='detection_id',validate='many_to_one')
        if len(f)!=len(keys):
            raise ValueError('Lost production member '+name)
        f=geometry(f,groups,models)
        colours=measured_colours(f.detection_id[f.survey.eq('SDSS')],SDSS)
        f=f.join(colours,on='detection_id')
        f['origin']=name
    else:
        f=pd.DataFrame({'physical_id':pd.Series(dtype=str)})
    tmp=dest.with_suffix('.tmp')
    f.to_parquet(tmp,index=False)
    tmp.replace(dest)
    t=dict(input=identity,signature=signature,sha=digest(dest),sources=len(a),rows=len(f))
    save_json(receipt,t)
    return t

def run(b,workers,limit):
    global COMMON
    root=b/'v2.9'
    inv=read_summary(root/'inventory.json')
    registry=b/'v2.4/joint/registration/private_full_coordinate_plan.json'
    groups,models,version,_=context(b)
    if digest(registry)!=inv['registry'] or version!=inv['reference'] or digest(b/'v2.8/adoption/release.json')!=inv['release']:
        raise ValueError('Different production frame')
    selected=selection(b,read_summary(registry)['cores'])
    paths=[Path(__file__),Path('docs/chromatic_protocol_v29.md'),root/'inventory.json']
    paths.extend(b/'v2.8/adoption/science'/('private_'+label+'.parquet') for label in ('spectra','HLC','GPS1+'))
    sig=sha256(''.join(map(digest,paths)).encode()).hexdigest()
    save_json(root/'private_visit_design.json',dict(sha=sig,origins=[e['core'] for e in selected]))
    (root/'visits').mkdir(exist_ok=True)
    COMMON=b,sample_labels(b),groups,models,sig
    print('origins',len(selected),'sample labels',len(COMMON[1]),flush=True)
    if limit:
        selected=selected[::max(1,len(selected)//limit)][:limit]
    total=0
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i,t in enumerate(pool.map(one,selected)):
            total+=t['sources']
            if i%50==0:
                print(i+1,total,flush=True)
    print('Complete',len(selected),total)

if __name__=='__main__':
    import sys
    assert os.environ.get('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion',*map(int,sys.argv[1:]))
