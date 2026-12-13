"""Post-lock sensitivity and same-exposure map support. No gate changed here."""
from pathlib import Path
import os
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from .io import digest,read_summary,save_json
from .paired_reference_v27 import prepare
from .chromatic_visits_v29 import geometry,SDSS
from .chromatic_model_v29 import features,offset
from .production_targets_v27 import context
from .closure_pilot_v210 import frames
from .closure_diagnostics_v210 import positions
from .closure_panels_v210 import boundaries

def sandwich(f,kinds=('DECam/g','DECam/r')):
    rows=[]
    scores=[]
    for k in kinds:
        g=f[(f.role=='fresh')&(f.kind==k)].copy()
        g['seeing']=g.fwhm.where(g.fwhm.between(.3,5))
        g['seeing']=g.seeing.fillna(g.seeing.median()).fillna(0.)
        m=g.magnitude.where(g.magnitude.between(12,30))
        g['variation']=(m-m.groupby(g.physical_id).transform('median')).fillna(0)
        g['point']=g['shape'].eq('point').astype(float)
        g['seeing_shape']=g.seeing*g.point
        g['zline']=g.Z.fillna(0.)
        fields=['predictor','dc','dm','seeing','variation','point','seeing_shape','zline']
        outcomes=['rawpar','rawperp','newpar','newperp']
        g=g.loc[g.groupby('group').physical_id.transform('nunique')>=3].dropna(subset=outcomes+fields)
        x=g[fields]
        x=(x-x.groupby(g.group).transform('mean')).to_numpy()
        y=g[outcomes].clip(-600,600)
        y=(y-y.groupby(g.group).transform('mean')).to_numpy()
        w=1./g.groupby('physical_id').physical_id.transform('size').to_numpy()
        inv=np.linalg.pinv(x.T@(w[:,None]*x),rcond=1.e-8)
        beta=inv@(x.T@(w[:,None]*y))
        rows.append(beta[0])
        scores.append(pd.DataFrame((x@inv[0]*w)[:,None]*(y-x@beta)).groupby(g.night.to_numpy(),dropna=False).sum())
    coef=np.stack(rows)
    joint=pd.concat(scores,axis=1).fillna(0).to_numpy()
    rng=np.random.default_rng(210)
    draw=coef+(rng.standard_normal((499,len(joint)))@joint).reshape(-1,len(kinds),4)
    rms=np.sqrt((draw**2).mean(1))
    return dict(point=np.sqrt((coef**2).mean(0)),night_count=len(joint),paired_linearized_interval=np.percentile(
        rms[:,2:]-rms[:,:2],[2.5,50,97.5],axis=0))

def all_held(task):
    # The old paired subset deliberately retained only one in 64 holdouts.
    # For these two science panels unthin the holdouts, never the training set.
    from .unified_selection_v27 import sdss_rows,native_quality
    from .chromatic_visits_v29 import native
    b,e,_,archive=task
    file=b/'v2.6/visits'/(e['core']+'.parquet')
    note=read_summary(file.with_suffix('.json'))
    if not note['rows']:return pd.DataFrame()
    assert digest(file)==note['sha256'] and e['source_receipt_sha256']==note['ticket']['source']
    x=pd.read_parquet(file,filters=[('is_holdout','=',True)])
    if x.empty:return x
    flags=native(Path(e['source']),e,set(x.detection_id))
    early=sdss_rows(flags.loc[flags.survey.eq('SDSS'),'detection_id'],archive)
    flags['native_good']=native_quality(flags,early)
    x=x.join(flags.set_index('detection_id').native_good,on='detection_id')
    assert x.native_good.notna().all()
    return x

def subset(b,full=False,trial=None):
    w=b/'v2.10'
    centres=sorted(set((x['ra'],x['dec']) for x in read_summary(w/'panels.json')['local']))
    entries=read_summary(b/'v2.4/joint/registration/private_full_coordinate_plan.json')['cores']
    use=[]
    for e in entries:
        l,r=e['spec']['ra']
        bot,top=e['spec']['dec']
        if any(l<a+1.01 and r>a-1.01 and bot<d+1.01 and top>d-1.01 for a,d in centres):
            use.append((b,e,False,SDSS))
    print('full held fields',len(use),flush=True)
    with ProcessPoolExecutor(max_workers=12) as pool:
        g=pd.concat(pool.map(all_held if full else prepare,use),ignore_index=True)
    groups,models,sha,_=context(b)
    g=g[g.native_good & g.is_holdout & g.group.isin(groups)].copy()
    assert g.detection_id.is_unique
    g['physical_id']='gal:'+g.reference.astype(str)
    g['role']='held'
    g['sample']='galaxy'
    early=g.survey.eq('SDSS')
    g['ri']=g.psf_ri.where(early)
    g['gi']=g.color.where(early)
    g['r']=g.physical_id.map(g.loc[early & g.magnitude.between(12,30)].groupby('physical_id').magnitude.median())
    g=geometry(g.drop(columns=['component']),groups,models)
    g=offset(features(g),models)
    gal=read_summary(w/'galaxy.json' if trial is None else trial/'response.json')
    gf=dict(terms=[[k,'dcr'] for k in gal['kinds']],coefficient=gal['coefficient'])
    g=positions(g,gf,models,frames(w if trial is None else trial))
    rows=[]
    for a,d in centres:
        tile=g[g.ra_deg.between(a-1,a+1)&g.dec_deg.between(d-1,d+1)].copy()
        for k in ['APO/r','DECam/g','DECam/r']:
            s=tile[tile.kind==k]
            token=s.group.value_counts().index[0]
            h=s[s.group==token].copy()
            scale=16 if full else 8
            h['i']=np.floor((h.ra_deg-a)*scale)
            h['j']=np.floor((h.dec_deg-d)*scale)
            fields=[t+c for t in ['pre','raw','new'] for c in 'en']
            by=h.groupby(['i','j'])
            bins=by[fields].median().join(by.size().rename('n')).reset_index()
            bins=bins[bins.n>=3]
            rows.append(dict(ra=a,dec=d,kind=k,mjd_tt=float(h.observation_time.median()),
                n=len(h),ng=len(bins),token=token,bins=bins.to_numpy(),median=h[fields].median().to_numpy()))
            print(k,len(h),len(bins),flush=True)
    all_edges=boundaries(b,[r['token'] for r in rows])
    for x in rows:
        edges=all_edges[x.pop('token')].copy()
        a,d=x['ra'],x['dec']
        edges[:,:,0]=(edges[:,:,0]-a+180)%360-180+a
        x['boundary']=edges[(abs(edges[:,:,0]-a).min(1)<1.5)&(abs(edges[:,:,1]-d).min(1)<1.5)]
    return rows

def run(b):
    w=b/'v2.10'
    d=read_summary(w/'decision.json')
    assert not d['paired_pass']
    diag=read_summary(w/'diagnostics.json')
    assert digest(w/'private_positions.parquet')==diag['positions']
    x=sandwich(pd.read_parquet(w/'private_positions.parquet'))
    np.testing.assert_allclose(x['point'],diag['geometry'],atol=1.e-7)
    print('paired check',x,flush=True)
    save_json(w/'check.json',dict(selection=digest(w/'decision.json'),sensitivity=x,local=subset(b)))
if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    import sys
    b=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    if 'native' in sys.argv:
        save_json(b/'v2.10/native.json',dict(check=digest(b/'v2.10/check.json'),scale=16,local=subset(b,True)))
    else:
        run(b)
