"""Read signed sparse histories. Output aggregate denominators and transfer limits only."""
from pathlib import Path
import os,json,hashlib
import numpy as np
import pandas as pd
from test_v228_pairs import sha
from scipy.stats import beta
from deep_pm.unified_selection_v27 import observing_night
from v228_reverse import S,sky

assert __debug__ and os.getenv('SLURM_JOB_ID')
base=Path(os.environ['v']);root=base/'trace';out=base/'public/trace';out.mkdir(exist_ok=True,parents=True)
def save(name,df):
    if not isinstance(df,pd.DataFrame):df=pd.DataFrame(df)
    df.to_csv(out/(name+'.csv'),index=False)
def meta_path(c):return root/hashlib.sha256(c.encode()).hexdigest()[:24]
def read(which):
    rows=[]
    for c in cores:
        p=meta_path(c)/(which+'.parquet')
        assert sha(p)==signatures[c][p.name]
        h=pd.read_parquet(p)
        if len(h):rows.append(h.assign(core=c))
    return pd.concat(rows,ignore_index=True) if rows else pd.DataFrame()

assert sha(root/'target.parquet')==(root/'target.sha').read_text()
d=pd.read_parquet(root/'target.parquet')
cores=d.core.unique()
signatures={c:json.loads((meta_path(c)/'proved.json').read_text()) for c in cores}
assert d.groupby('q').core.nunique().max()==1
old=d[d.series.eq('v229')].copy()
new=d[d.series.eq('v230')].copy()
f=read('visits')
matching=read('matches')
ann=read('ann')
p=read('positive')
G=json.loads((root/'geo.json').read_text())
assert sha(root/'geo.parquet')==G['sha']
geo=pd.read_parquet(root/'geo.parquet')
external=d.drop_duplicates('q').set_index('q')
assert not f.duplicated(['q','detection_id']).any()
t=f.loc[f.old_exact].copy()
assert [len(t),t.q.nunique(),len(old)]==[191,140,147]
assert (old.set_index('q').nmeas.reindex(t.q.unique())==t.groupby('q',sort=False).size()).all()
assert t.survey.eq('SDSS').all() and t.ok_t.sum()==0
if 'time_band_status' not in f:
    f['time_band_status']=np.where(f.ref_r.eq(True),'r_reference','reference_band_unverified')
    t=f[f.old_exact].copy()
x=t.join(external[['region','samp','pi1','pi2','w']],on='q')
x['valid_tai']=x.tai_r.between(4e9,6e9)
x['zero_dra']=x.offsetra_r.eq(0)
x['zero_ddec']=x.offsetdec_r.eq(0)
x['unique_alternate']=x.other_unique.eq(True)&x.nref.eq(1)&x.ref_r.eq(False)
x['other_failure']=~(x.ok_net&x.ok_xy&x.ok_flag&x.ok_err)
x['restorable']=x.ref_r.eq(True)&x.valid_tai&~x.other_failure
x['tt_missing']=~np.isfinite(x.observation_time)
x['tt_scale']=x.time_scale.eq('TT')
x['flag_fail']=~x.ok_flag;x['xy_fail']=~x.ok_xy;x['sigma_fail']=~x.ok_err;x['reference_fail']=~x.ok_net
x['early_in_fit']=x.detection_id.isin(matching.loc[matching.fitted,'detection_id'])
x['alternate_flag']=x.time_band_status.eq('reference_band_unverified')
fields='valid_tai zero_dra zero_ddec ref_r unique_alternate other_failure restorable tt_missing tt_scale flag_fail xy_fail sigma_fail reference_fail early_in_fit alternate_flag csv_present run_primary'.split()
for band in 'ugriz':
    x['epoch_'+band]=x['tai_'+band].between(4e9,6e9)
    fields.append('epoch_'+band)
assert x.early_in_fit.sum()==0
save('epoch_loss',[dict(group=g,events=len(y),identities=y.q.nunique(),cores=y.core.nunique(),fields=y[['run','camcol','field']].drop_duplicates().shape[0],
                       **{c:int(y[c].sum()) for c in fields})
                     for g,y in [('all',x),*x.groupby('first_loss')]])
save('epoch_band',x.groupby('reference',as_index=False).agg(events=('q','size'),identities=('q','nunique'),cores=('core','nunique'),offset_r_median=('offset_abs','median'),valid_tai=('valid_tai','sum')))
save('epoch_regions',[dict(region=region,n=len(y),n_exact=int(y.nmeas.gt(0).sum()),visits=int(y.nmeas.sum()),cores=y.core.nunique(),
                          pi1_min=y.pi1.min(),pi1_max=y.pi1.max(),pi2_min=y.pi2.min(),pi2_max=y.pi2.max(),
                          pi_min=(1/y.w).min(),pi_max=(1/y.w).max(),weight_sum=y.w.sum(),weights_sq=(y.w**2).sum())
                      for region,y in old.groupby('region')])
controls=[]
if not p.empty:
    p=p.merge(x[['detection_id','sdss_err_mas','region']],on='detection_id',validate='1:1')
    p=p.drop_duplicates(['run','camcol','field','paired_id'])
    for name,z in [('all',p),*p.groupby('region')]:
        y=z[z.passed];r=abs(y.err_s);off=abs(y.probe_err_s)
        ratio=r*1.e3/(365.25*86400*y.sdss_err_mas)
        bad=int(y.wrong_band.sum())
        controls.append(dict(region=name,controls=len(z),passed=len(y),fields=y[['run','camcol','field']].drop_duplicates().shape[0],
                delta_mag_p50=abs(y.delta_mag).median(),delta_mag_max=abs(y.delta_mag).max(),error_s_median=y.err_s.median(),abs_s_p68=r.quantile(.68),
                abs_s_p95=r.quantile(.95),abs_s_max=r.max(),motion1000_max_mas=r.max()*1000/(365.25*86400),
                motion1000_vs_original_sigma_max=ratio.max(),wrong_band=bad,wrong_band_upper95=beta.ppf(.95,bad+1,len(y)-bad) if len(y)>bad else np.nan,
                rejected_r_stamp_abs_s_p68=off.quantile(.68),rejected_r_stamp_abs_s_max=off.max()))
save('epoch_control',controls or [dict(region='all',controls=0,passed=0)])
print('legacy',len(x),x.first_loss.value_counts().to_dict(),'band',x.reference.value_counts().to_dict(),controls[:1])

# Preserve disconnected and ambiguous signed histories. A cone hit has no automatic identity.
xy=external.loc[f.q]
f=f[np.linalg.norm(sky(f.ra_deg.to_numpy(),f.dec_deg.to_numpy())-sky(xy.ra.values,xy.dec.values),axis=1)*S<=.5].copy()
ref=matching.drop_duplicates(['core','detection_id','historic','reason'])
tracks=f[['core','q','detection_id','survey']].merge(ref,on=['core','detection_id'],how='left')
tracks['has_track']=tracks.historic.notna()
tracks['actual_fit']=tracks.fitted.eq(True)
tracks['touch_conflict']=tracks.competing.eq(True)|tracks.reason.fillna('').str.startswith(('multiple','ambig','unresolved','compet'))
tracks['touch_bad']=tracks.reason.eq('excluded_bad_or_unusable_position')
tracks['touch_mag']=tracks.reason.eq('r_at_least_23_5')
tracks['touch_unknown']=tracks.reason.isna()
tt=tracks[tracks.has_track].groupby(['q','historic']).survey.nunique()
dual=set(tt[tt==2].index.get_level_values('q'))
dft=tracks[tracks.actual_fit].groupby(['q','historic']).survey.nunique()
dual_fit=set(dft[dft==2].index.get_level_values('q'))
time=np.isfinite(f.observation_time)&f.time_scale.eq('TT')
f.loc[time,'physical_night']=observing_night(f[time]).to_numpy()
geo['observation_time']=geo.tt
geo['physical_night']=observing_night(geo)
f['camera']=f.instrument.fillna('unknown').where(f.survey!='SDSS','APO')
src=new.set_index('q').copy()
n=tracks.groupby('q')[['has_track','actual_fit','touch_conflict','touch_bad','touch_mag','touch_unknown']].max()
src=src.join(n).fillna({k:False for k in n.columns})
src['joint_track']=src.index.isin(dual)
src['joint_fit']=src.index.isin(dual_fit)
src['multiple_tracks']=src.index.isin(tracks.groupby('q').historic.nunique().loc[lambda s:s>1].index)
src['common_pass']=src.tok&src.xok
src['old_core']=src.seen_core
src['old_identity']=src.seen_q
src['origin_missing']=src.external.isna()
src['kept']=src.quad.isin(['onlyT','both'])
src['early_history']=src.first_reason.eq('SINGLE_NSC')
src['two_history']=src.first_reason.eq('TWO')
src['missing_history']=src.first_reason.eq('NO_HIST')
src['one_sided_x']=src.xok&src.quad.eq('onlyX')
src['near_both']=True
src['good_both']=True
src['old_scan']=False
src['shared_scan']=False
stage=[]; visits=[]; support=[]; combinations=[]
for survey,prefix in [('SDSS','s'),('NSC','n')]:
    actual=f[f.survey==survey].copy()
    actual['direct']=actual.q.isin(src.index)
    actual['ok_epoch']=actual.ok_t
    actual['finite']=actual.ok_t&actual.ok_xy&actual.ok_err
    actual['flagged']=actual.finite&actual.ok_flag
    actual['right_band']=actual.ref_r.eq(True) if prefix=='s' else True
    actual['has_stamp']=actual.tai_r.between(4e9,6e9) if prefix=='s' else actual.ok_t
    actual['refstamp']=actual.has_stamp&actual.right_band
    geo0=geo[geo.survey==survey].copy()
    geo0['camera']=geo0.instrument.fillna('unknown')
    support.append(geo0.assign(panel='polygon'))
    support.append(actual.assign(panel='visits'))
    support.append(actual[actual.usable].assign(panel='usable'))
    obs=actual[actual.direct]
    pooled=geo0.loc[geo0.q.isin(src.index)]
    bits=ann[ann.survey.eq(survey)]
    for key,g in [('geom',pooled),('det',obs),('good',obs[obs.usable])]:
        group=g.groupby('q')
        cnt=group.exposure_id.nunique()
        nights=group.physical_night.nunique()
        src[prefix+'_'+key]=src.index.isin(cnt.index)
        src[prefix+'_'+key+'_n']=cnt.reindex(src.index,fill_value=0)
        src[prefix+'_'+key+'_multi']=src[prefix+'_'+key+'_n']>=2
        src[prefix+'_'+key+'_night']=nights.reindex(src.index,fill_value=0)
        src[prefix+'_'+key+'_nights2']=src[prefix+'_'+key+'_night']>=2
        src[prefix+'_'+key+'_year']=src.index.isin((group.observation_time.max()-group.observation_time.min()).loc[lambda v:v>=365.25].index)
    src[prefix+'_proxy']=src.index.isin(bits.q)
    src[prefix+'_r5']=bits.groupby('q').r5.max()
    src[prefix+'_edge']=src.index.isin(pooled.loc[pooled.edge_arcsec.lt(3),'q'])
    src[prefix+'_depth_ok']=np.isfinite(src[prefix+'_r5'])
    src[prefix+'_complete_geom']=not (prefix=='n' and G['missing'])
    src[prefix+'_unknown']=~src[prefix+'_geom']&~src[prefix+'_complete_geom']
    src[prefix+'_off']=~src[prefix+'_geom']&~src[prefix+'_det']&~src[prefix+'_unknown']
    src[prefix+'_geo_miss']=~src[prefix+'_geom']&src[prefix+'_det']
    src[prefix+'_blank']=src[prefix+'_geom']&~src[prefix+'_det']
    src[prefix+'_rejected']=src[prefix+'_det']&~src[prefix+'_good']
    src[prefix+'_notime']=src[prefix+'_det']&~src.index.isin(obs.loc[obs.ok_epoch,'q'])
    src[prefix+'_badflag']=src[prefix+'_det']&~src.index.isin(obs.loc[obs.ok_flag,'q'])
    src[prefix+'_noerr']=src[prefix+'_det']&~src.index.isin(obs.loc[obs.ok_err,'q'])
    src[prefix+'_nonet']=src[prefix+'_det']&~src.index.isin(obs.loc[obs.ok_net,'q'])
    src['near_both']&=src[prefix+'_det']
    src['good_both']&=src[prefix+'_good']
    if prefix=='s':
        sw=geo0[['q','exposure_id']].join(external.samp,on='q')
        historical=set(sw.loc[sw.q.isin(old.q),'exposure_id'])
        overlap=set(sw.loc[sw.samp.eq('dev'),'exposure_id'])&set(sw.loc[sw.samp.eq('held'),'exposure_id'])
        src['old_scan']=src.index.isin(sw[sw.exposure_id.isin(historical)].q)
        src['shared_scan']=src.index.isin(sw[sw.exposure_id.isin(overlap)].q)
        src['s_r_mismatch']=src.s_det&~src.index.isin(obs.loc[obs.right_band,'q'])
        src['s_r_only_failure']=src.s_rejected&src.index.isin(obs.loc[(~obs.right_band)&obs.has_stamp&obs.ok_err&obs.ok_xy&obs.ok_flag&obs.ok_net,'q'])
    # Unique per identity, with sequential pass/fail; physical visits counted separately.
    current=pd.Series(True,index=src.index)
    for key in ['det','has_stamp','refstamp','ok_epoch','finite','flagged','usable']:
        success=src.index.isin(obs.q if key=='det' else obs.loc[obs[key],'q'])
        assert not (success&~current).any()
        unknown=(current&~success&src[prefix+'_unknown']) if key=='det' else pd.Series(False,index=src.index)
        for labels,w in src.groupby(['region','band','quad']):
            prior=current[w.index]
            passed=pd.Series(success,index=src.index)[w.index]
            u=unknown[w.index]
            stage.append(dict(region=labels[0],band=labels[1],quad=labels[2],survey=survey,step=key,initial=len(w),
                        entered=prior.sum(),passed=passed.sum(),rejected=(prior&~passed&~u).sum(),unknown=u.sum(),weighted_input=w.w[prior].sum(),
                        weighted_pass=w.w[passed].sum(),weighted_reject=w.w[prior&~passed&~u].sum(),weighted_unknown=w.w[u].sum()))
        current=pd.Series(success,index=src.index)
save('stage',stage)
cohort=pd.concat(support,ignore_index=True)
cohort=cohort[cohort.q.isin(src.index)].join(src[['region','band']].rename(columns={'band':'r_bin'}),on='q')
cohort['band']=cohort.band.fillna('unknown')
save('exposures',cohort.groupby(['panel','survey','region','r_bin','camera','band']).agg(rows=('q','size'),objects=('q','nunique'),
                   n_exposure=('exposure_id','nunique'),n_night=('physical_night','nunique'),n_target_nights=('physical_night','count')).reset_index())
src.to_parquet(root/'diagnostic.parquet')

# Per-region, endpoint and outcome statistics with paired draws within the
# registered core/role design strata. Draw all sampled clusters even where
# a post-stratum contains no observations in a particular core.
frame=pd.read_parquet(root/'frame.parquet')
save('frame',frame)
save('sampling',[dict(region=key[0],samp=key[1],band=key[2],kind=key[3],n=len(z),ncores=z.core.nunique(),pi1_min=z.pi1.min(),
                      pi1_max=z.pi1.max(),pi2_min=z.pi2.min(),pi2_max=z.pi2.max(),wt_min=z.w.min(),wt_max=z.w.max(),
                      wt_sum=z.w.sum(),wt_sq=z.w.pow(2).sum(),n_seen_core=z.seen_core.sum(),n_seen_id=z.seen_q.sum())
                 for key,z in new.groupby(['region','samp','band','kind'])])

rng=np.random.default_rng(230)
ids=src[['section','core']].drop_duplicates().sort_values(['section','core']).reset_index(drop=True)
draw=np.zeros((5000,len(ids)))
for sec,z in ids.groupby('section'):
    draw[:,z.index]=rng.multinomial(len(z),np.full(len(z),1/len(z)),size=len(draw))
src['off_overlap']=~(src.old_identity|src.old_core|src.old_scan|src.shared_scan)
src['region_core']=src.region+'_'+src.core
src=src.reset_index().merge(ids.reset_index().rename(columns={'index':'unit'}),how='left',validate='m:1')
assert src.q.is_unique
metrics='xok tok common_pass one_sided_x kept origin_missing dual_known joint_track joint_fit multiple_tracks touch_bad touch_mag touch_unknown touch_conflict near_both good_both s_r_mismatch s_r_only_failure old_identity old_core old_scan shared_scan off_overlap'.split()
src['dual_known']=src.quad.eq('both')
for pf in ['s','n']:
    metrics.extend([pf+'_'+n for n in 'geom geom_multi geom_nights2 geom_year det det_multi det_nights2 det_year good good_multi good_nights2 good_year proxy edge depth_ok unknown off geo_miss blank rejected notime badflag noerr nonet'.split()])
for pf in ['s','n']:
    src[pf+'_saw_prior']=src[pf+'_blank'] & src[pf+'_proxy']
    metrics.append(pf+'_saw_prior')
src['time_withheld_x_only']=src.one_sided_x&src.s_r_only_failure
src['no_geo_or_time']=~src.s_geom|~src.n_geom|(~src.s_good_multi&~src.n_good_multi)
metrics+=['time_withheld_x_only','no_geo_or_time']
def weighted(panel,subkey,z,indices,names):
    if not len(z):return []
    w=z.w.values
    m=z[names].to_numpy(float)
    unit=z.unit.values.astype(int)
    use=np.unique(unit)
    station=np.zeros((len(ids),len(names)+1))
    np.add.at(station,unit,np.column_stack([w,m*w[:,None]]))
    by=station[use]
    support=by[:,0]**2
    rep=draw[:,use]@by
    ok=rep[:,0]>0
    ratios=rep[ok,1:]/rep[ok,0:1]
    low,high=np.quantile(ratios,[.025,.975],axis=0)
    total=m.sum(0)
    weighted_total=by[:,1:].sum(0)
    return [dict(panel=panel,level=subkey,region=indices[0],band=indices[1],metric=n,
               n=len(z),n_true=int(total[j]),wt_sum=w.sum(),wt_true=weighted_total[j],frac=weighted_total[j]/w.sum(),
               boots=ok.sum(),lo=low[j] if len(use)>1 else np.nan,hi=high[j] if len(use)>1 else np.nan,n_cores=z.core.nunique(),
               n_units=len(use),neff_core=w.sum()**2/support.sum(),neff_id=w.sum()**2/(w@w),max_share=by[:,0].max()/w.sum())
            for j,n in enumerate(names)]
report=[];depth=[];arms=[];cvals={}
for idx,h in src.groupby(['region','band']):
    panels=[('all','all',h),('onlyX_pass','all',h[h.one_sided_x]),('joint_pass','all',h[h.common_pass]),('disjoint','all',h[h.off_overlap])]
    for k in ['quad','kind','samp']:
        panels.extend((k,v,z) for v,z in h.groupby(k) if k!='kind' or v not in ['both','onlyT','none'])
    for k,v,z in panels:
        if len(z)<10 and k not in ('all','samp'):continue
        report.extend(weighted(k,v,z,idx,metrics))
    for pf in ['s','n']:
        dist=h[pf+'_r5']-h.reference_r
        bins=np.select([dist.isna(),dist.lt(-.5),dist.lt(0),dist.lt(.5)],['missing','lt_minus05','minus05_to_0','0_to_05'],default='ge05')
        for val,z in h.groupby(bins):
            if len(z)<10:continue
            depth.extend(weighted(pf+'_depth',val,z,idx,[pf+'_det',pf+'_good',pf+'_geom',pf+'_blank',pf+'_rejected']))
        for layer in ['geom','det','good']:
            c=pf+'_'+layer+'_n'
            m=pf+'_'+layer+'_night'
            for name in [c,m]:
                for k,z in h.groupby(pd.cut(h[name],[-1,0,1,2,4,9,np.inf],labels=['0','1','2','3-4','5-9','10+']),observed=True):
                    arms.append(dict(region=idx[0],band=idx[1],survey=pf,key=name,level=k,sample=len(h),objects=len(z),wt_sample=h.w.sum(),wt_objects=z.w.sum()))
    if idx[0]!='S' and idx[1] in [21,22]:
        term=h.tok.astype(int)-h.xok.astype(int)
        breakdown=pd.DataFrame(dict(D=term,common=term*h.dual_known,onlyT=term*h.quad.eq('onlyT')))
        only=term*h.quad.eq('onlyX')
        reason=np.select([h.s_off,h.s_blank,h.s_r_only_failure,h.s_rejected,h.n_off,h.n_blank,h.n_rejected,~h.s_good_multi&~h.n_good_multi,h.joint_fit],
                         ['s_off','s_blank','s_band','s_other','n_off','n_blank','n_other','not_multi','fit_track'],default='unresolved')
        for k in ['s_off','s_blank','s_band','s_other','n_off','n_blank','n_other','not_multi','fit_track','unresolved']:
            breakdown[k]=only*(reason==k)
        assert (breakdown.iloc[:,1:].sum(1)==term.values).all()
        y=np.column_stack([np.ones(len(h)),breakdown.to_numpy()])
        allwt=np.zeros((len(ids),y.shape[1]))
        np.add.at(allwt,h.unit.values,y*h.w.to_numpy()[:,None])
        yy=np.vstack([allwt.sum(0),draw@allwt])
        cvals[idx]=100*yy[:,1:]/yy[:,0:1]
save('rates',report)
save('depth',depth)
save('support',arms)
calc=cvals['H',22]-cvals['L',22]-cvals['H',21]+cvals['L',21]
assert np.max(abs(calc[:,0]-calc[:,1:].sum(1)))<1.e-8
save('difference',[dict(region=r,band=b,metric=term,estimate_pp=value[0,j],lo=np.quantile(value[1:,j],.025),hi=np.quantile(value[1:,j],.975))
                   for (r,b),value in [*cvals.items(),(('HL',0),calc)] for j,term in enumerate(breakdown.columns)])
summary=dict(roles='saved v229, registered v230',n_observed=len(src),nearly_legacy=len(t),fields=len(cores),
             design_sha=sha(Path('trace_design.json')),source_sha=sha(root/'target.parquet'),
             retained_frame=int(frame.loc[frame.covered,'N'].sum()),missing_frame=int(frame.loc[~frame.covered,'N'].sum()),
             geo=G,bootstrap_replications=5000,seed=230)
(out/'receipt.json').write_text(json.dumps(summary,indent=2))
print('P1 independent traces',summary)
