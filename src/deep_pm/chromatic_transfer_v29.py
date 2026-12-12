"""Post-lock tests, without refitting, tuning or substituting validation sources."""
import os
from pathlib import Path
import pandas as pd
import numpy as np
from .io import read_summary,digest,save_json
from .chromatic_pilot_v29 import pm_summary,strata,amplitude


def matched_fields(f,cols):
    # Compare each cell directly to its external complement. Identical discrete
    # covariate distribution within a pair, no extrapolation to unobserved strata.
    f=f.copy()
    f['mag']=np.floor(f.refmag)
    f['colour']=f.obs_gi.ge(.7)
    f['psf']=np.floor(f.seeing/.5).fillna(-1)
    f['span']=np.floor(f.span_years/5.)
    f['coverage']=np.floor(np.log2(f.visits))
    f['mixture']=np.floor(3*f.blue.clip(upper=.999))
    f['multi']=f.early>1
    keys=['mag','colour','psf','span','coverage','mixture','multi','major']
    f['stratum']=f.groupby(keys).ngroup()
    f=f.dropna(subset=['stratum'])
    out=[]
    for k,t in f.groupby('cell'):
        comp=f.loc[f.cell!=k]
        sizes=t.groupby('stratum').size()
        other=comp.groupby('stratum').size()
        weights=pd.concat([sizes,other],axis=1).dropna().min(axis=1)
        weights=weights.loc[weights>=3]
        if weights.sum()<30:
            continue
        stats=[]
        for sub in [t,comp]:
            u=sub.loc[sub.stratum.isin(weights.index)]
            m=u.groupby('stratum')[cols].median()
            w=u.stratum.map(weights)/u.groupby('stratum').cell.transform('size')
            stats.append(dict(n=len(u),ess=w.sum()**2/(w@w),
                runs=u.run.nunique(),nights=u.night.nunique(),
                raw=sub[cols].median().to_numpy(),common_unweighted=u[cols].median().to_numpy(),
                standardized=np.average(m.loc[weights.index],axis=0,weights=weights)))
        out.append(dict(cell=int(k),bins=len(weights),mass=weights.sum(),sky=stats[0],other=stats[1]))
    return out


def errors_by_bin(b,p,v):
    rows=[]
    root=b/'v2.8/adoption/science'
    for title in ['HLC','GPS1+','QSO']:
        f=p.loc[p['sample']==title].copy()
        if title=='QSO':
            f['dm_e'],f['dm_n']=f.basee,f.basen
        else:
            a=pd.read_parquet(root/('private_'+title+'.parquet'),
                 columns=['ground_id','matched','dm_e','dm_n','adopted_e','adopted_n'])
            a=a.loc[a.matched].rename(columns={'ground_id':'physical_id'})
            f=f.merge(a,on='physical_id',how='left',validate='one_to_one')
            if not (np.hypot(f.adopted_e-f.basee,f.adopted_n-f.basen)<1.e-4).all():
                raise ValueError('External motion identity mismatch')
        for key,g in f.groupby(pd.cut(f.refmag,[15,20,21,22,23,23.5],right=False),observed=True):
            for supported,t in g.groupby('ok'):
                delta=t[[v+'e',v+'n']].to_numpy()-t[['basee','basen']].to_numpy()
                before=t[['dm_e','dm_n']].to_numpy()
                after=before+delta
                se=t[['se_e','se_n']].to_numpy()
                rows.append(dict(catalogue=title,band=str(key),supported=bool(supported),parent=len(g),
                    c0=pm_summary(before),trial=pm_summary(after),median_delta=np.median(delta,axis=0),
                    trial_median_error=np.median(se,axis=0),runs=t.run.nunique(),nights=t.night.nunique(),
                    trial_axis_coverage=np.mean(abs(after)<=se,axis=0) if title=='QSO' else None))
    return rows


def run(b):
    root=b/'v2.9'
    decision=read_summary(root/'decision.json')
    v=decision['choice']
    path=root/'private_final.parquet'
    assert read_summary(root/'paired.json')['sha']==digest(path)
    pilot=root/'private_pilot.parquet'
    assert read_summary(root/'pilot.json')['sha']==digest(pilot)
    p=pd.read_parquet(path)
    stats=errors_by_bin(b,p,v)
    q=p.loc[p['sample'].eq('QSO')&p.ok&p.refmag.ge(21)&p.refmag.lt(23)]
    a=pd.read_parquet(pilot,columns=['physical_id','role','kind','fwhm','survey','band','night',
        'span_years','maximum_group_leverage','observation_time','sec_z','dec_deg','ra_deg','supported'])
    a=a.loc[a.physical_id.isin(q.physical_id)].copy()
    early=a.survey.eq('SDSS')
    late=a.loc[~early].copy()
    late['seeing']=pd.to_numeric(late.fwhm,errors='coerce')
    late['seeing']=late.seeing.where(late.seeing.between(.3,5))
    late['blue']=late.band.isin(['g','u'])
    late['instrument']=late.kind.str.split('/').str[0]
    factors=late.groupby('physical_id').agg(seeing=('seeing','median'),blue=('blue','mean'),
        leverage=('maximum_group_leverage','first'),ra=('ra_deg','first'),dec=('dec_deg','first'))
    factors['major']=late.groupby(['physical_id','instrument']).size().unstack(fill_value=0).idxmax(axis=1)
    factors['early']=a.loc[early].groupby('physical_id').night.nunique()
    q=q.join(factors,on='physical_id')
    # Sensitivity only. The signed final endpoint uses inverse weighted
    # empirical CDF, which chooses the lower middle value at exactly 1/2.
    # Development used pandas' midpoint median. Never overwrite the endpoint.
    ss=strata(q)
    sensitivity=dict(even=int((ss.groupby('stratum').size()%2==0).sum()),
        total=ss.stratum.nunique(),midpoint=[amplitude(q,k) for k in ('base',v)],
        frozen_lower=read_summary(root/'pm_endpoint.json')['field'])
    scope=[]
    for k,g in a.loc[a.supported].groupby('kind'):
        scope.append(dict(kind=k,n=len(g),sources=g.physical_id.nunique(),groups=g.night.nunique(),
            secz=np.percentile(g.sec_z,[5,50,95]),dec=np.percentile(g.dec_deg,[5,50,95]),
            mjd=np.percentile(g.observation_time,[5,50,95])))
    cols=['basee','basen',v+'e',v+'n']
    sky=matched_fields(q,cols)
    impact=[]
    for name,cuts in [('span_years',[0,5,10,15,20,100]),('leverage',[0,.5,.75,.9,1.01,np.inf]),
                      ('obs_gi',[-1,0,.7,1.5,4.01]),('early',[0,2,5,np.inf])]:
        for key,t in q.groupby(pd.cut(q[name],cuts,right=False),observed=True):
            if len(t)<30:
                continue
            base=t[cols[:2]].to_numpy()
            new=t[cols[2:]].to_numpy()
            impact.append(dict(variable=name,bin=str(key),c0=pm_summary(base),trial=pm_summary(new),
               delta_abs=np.percentile(np.linalg.norm(new-base,axis=1),[50,95])))
    save_json(root/'transfer.json',dict(locked=digest(root/'decision.json'),choice=v,external=stats,
       median_sensitivity=sensitivity,selected_support=scope,conditioned=impact,standardized=sky,columns=cols,sky_sources=len(q),
       definition='Final paired QSO 21–23. Each cell versus its complement. Weights=min counts, ≥3 each, sum≥30. '
       'Match on magnitude, g−i, median available NSC FWHM (missing separate), span, log2 visits, u+g share, '
       'single/multiple run and primary NSC instrument. Compare weighted means of within-stratum medians. '
       'Transfer stars use the historical signed external pairs. Differences include both catalogues and shared observations.'))


if __name__=='__main__':
    assert os.environ.get('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
