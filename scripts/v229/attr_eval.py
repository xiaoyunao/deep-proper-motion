"""v2.29 P1. Metadata-link replay only. All masks precede evaluation of motion."""
import json
import os
from pathlib import Path
import time
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.stats import beta
from v228_pairs import draw_rank, support, clean, sha

SEED=229
DRAWS=2000
BANDS={'21':(21,22),'22':(22,23),'23':(23,23.5),'21_23':(21,23)}
PRIOR={'21':[923519,830456,25397,36441,31225,820875,851746],
       '22':[795854,473690,132885,28382,160897,514615,462557],
       '23':[141848,24167,32361,3966,81354,41788,22999]}
PIN='2ff18ee3bab1cd3da56ba26ff2d546a1869c5ac5bed87e5dc3c867b1ca1ecffa'


def upper(k,n):
    """One-sided binomial upper bound under independent trials only."""
    if n==0:return None
    return 1. if k>=n else float(beta.ppf(.95,int(k)+1,int(n)-int(k)))


def ratio(n,d):
    n,d=np.broadcast_arrays(n,d)
    return np.divide(n,d,out=np.full(n.shape,np.nan),where=d>0)


def quantile(v,sim=False):
    good=v[np.isfinite(v)]
    d=dict(valid=len(good))
    if len(good)>=.95*DRAWS:
        d['lo'],d['hi']=np.quantile(good,[.025,.975])
        d['one_sided_hi']=np.quantile(good,.95)
        if sim:
            d['joint_lo'],d['joint_hi']=np.quantile(good,[.00625,.99375])
    return d


def fields(g):
    T=g['T'].to_numpy(bool)
    X=g['X'].to_numpy(bool)
    ext=g.external.isna().to_numpy()
    eligible=~T&ext
    z=g.patch.to_numpy(bool)
    assert not (z&~eligible).any()
    x=np.hypot(g.xiao_pm_e,g.xiao_pm_n).to_numpy()
    t=np.hypot(g.E,g.N).to_numpy()
    link=np.hypot(g.new_E,g.new_N).to_numpy()
    assert np.isfinite(link[z]).all() and np.isfinite(t[T]).all() and np.isfinite(x[X]).all()
    tbad=T&(t>20)
    xbad=X&(x>20)
    pbad=z&(link>20)
    assert np.array_equal(g.delta_ok,z&~pbad)
    neg=g.neg.to_numpy(bool)&eligible
    common=T&X
    return dict(opp=np.ones(len(g),bool),X=X,T=T,both=common,
          onlyX=X&~T,onlyT=T&~X,none=~T&~X,Xgood=X&~xbad,Tgood=T&~tbad,Xbad=xbad,Tbad=tbad,
          T_of_Xgood=common&~tbad,T_of_Xbad=common&tbad,Xout_Tin=common&xbad&~tbad,
          Xin_Tout=common&~xbad&tbad,out_both=common&xbad&tbad,in_both=common&~xbad&~tbad,
          eligible=eligible,eligible_with_X=eligible&X,neg_near=eligible&g.negnear.to_numpy(bool),
          neg=neg,neg_with_X=neg&X,near=eligible&g.new_d.le(.5).to_numpy(bool),
          wide=eligible&g.wide.to_numpy(bool),denied=eligible&g.denied.to_numpy(bool),
          new_label=z,new_label_good=z&~pbad,new_label_bad=pbad,onlyX_link=z&X,onlyX_link_good=z&X&~pbad,
          onlyX_link_bad=z&X&pbad,none_link=z&~X,none_link_good=z&~X&~pbad,
          new_Xout_Tin=z&X&xbad&~pbad,new_Xin_Tout=z&X&~xbad&pbad,
          new_out_both=z&X&xbad&pbad,new_in_both=z&X&~xbad&~pbad,
          replay=T|z,replay_good=(T&~tbad)|(z&~pbad),replay_bad=tbad|pbad,
          old_close_disagreement=g.changed.to_numpy(bool),occupied=g.was_occupied.to_numpy(bool),
          removed=T&~(T|z),transferred=T&z,physical_added=np.zeros(len(g),bool))


def metrics(m):
    def r(n,d):return 100*ratio(m[n],m[d])
    return dict(delta_solved_pp=r('new_label','opp'),delta_good_pp=r('new_label_good','opp'),
          before_good_pp=r('Tgood','opp'),after_good_pp=r('replay_good','opp'),Xgood_pp=r('Xgood','opp'),
          net_good_vs_X_pp=r('replay_good','opp')-r('Xgood','opp'),
          before_tail_pct=r('Tbad','T'),after_tail_pct=r('replay_bad','replay'),label_tail_pct=r('new_label_bad','new_label'),
          delta_tail_pp=r('replay_bad','replay')-r('Tbad','T'),
          delta_opp_tail_pp=r('new_label_bad','opp'),before_opp_tail_pp=r('Tbad','opp'),
          after_opp_tail_pp=r('replay_bad','opp'),neg_per_eligible=r('neg','eligible'),
          neg_per_opp=r('neg','opp'),neg_to_label_pct=r('neg','new_label'),
          onlyX_neg_to_label_pct=r('neg_with_X','onlyX_link'),
          delta_good_net_control_pp=r('new_label_good','opp')-r('neg','opp'),
          physical_added_pp=r('physical_added','opp'),old_loss_pct=r('removed','T'),
          conflict_transfer_pct=r('transferred','T'))


def summary_counts(block,flags,ix):
    k=block.max()+1
    return {key:np.bincount(block[b[ix]],minlength=k) for key,b in flags.items()}


def profile(g,ix,block,bag,base,rows,intervals):
    X=g['X'].to_numpy(bool)[ix]
    T=g['T'].to_numpy(bool)[ix]
    patch=g.patch.to_numpy(bool)[ix]
    x=g[['xiao_pm_e','xiao_pm_n']].to_numpy()[ix]
    t=g[['E','N']].to_numpy()[ix]
    link=g[['new_E','new_N']].to_numpy()[ix]
    both=X&T
    paired_T=both|(patch&X)
    new=t.copy()
    new[patch]=link[patch]
    assert np.array_equal(t[T],new[T])
    values={}
    for who,mask,pm in [('fixed_X',both,x),('fixed_T',both,t),('fixed_T_replay',both,new),
                        ('added_label',patch,link),('added_label_X',patch&X,x),('added_label_T',patch&X,link),
                        ('replay_pair_X',paired_T,x),('replay_pair_T',paired_T,new),
                        ('old_T',T,t),('replay_T',T|patch,new)]:
        n=mask.sum()
        rec=dict(base,sample=who,n=int(n))
        rows.append(rec)
        if n<30:continue
        tag=block[mask]
        q=pm[mask].astype(float)
        rad=np.hypot(q[:,0],q[:,1])
        med=np.median(q,axis=0)
        c=q-med
        rec.update(support(np.bincount(tag)))
        rec.update(E=med[0],N=med[1],mean_E=q[:,0].mean(),mean_N=q[:,1].mean(),
          std_E=q[:,0].std(ddof=1),std_N=q[:,1].std(ddof=1),
          nmad_E=1.4826*np.median(abs(c[:,0])),nmad_N=1.4826*np.median(abs(c[:,1])),
          rho=np.corrcoef(q.T)[0,1],n_gt20=int((rad>20).sum()),tail_pct=100*np.mean(rad>20))
        rec['P68'],rec['P95']=np.quantile(rad,[.68,.95])
        rec['central68'],rec['central95']=np.quantile(np.hypot(*c.T),[.68,.95])
        if who in ('fixed_X','fixed_T','fixed_T_replay','added_label'):
            for var,vec,p in [('E',q[:,0],.5),('N',q[:,1],.5),('P68',rad,.68)]:
                if who=='fixed_T_replay':
                    assert values['fixed_T',var][0]==rec[var]
                    dd=values['fixed_T',var][1]
                else:dd=draw_rank(vec,tag,bag,p)
                values[who,var]=(rec[var],dd)
                intervals.append(dict(base,metric=who+'_'+var,estimate=rec[var],**quantile(dd,var!='P68')))
    for var in ['E','N','P68']:
        t,v=values['fixed_T',var]
        for ref,short in [('fixed_T_replay','replay_minus_old_'),('fixed_X','T_minus_X_')]:
            x,w=values[ref,var]
            sign=1 if ref=='fixed_T_replay' else -1
            intervals.append(dict(base,metric=short+var,estimate=sign*(x-t),**quantile(sign*(w-v),var!='P68')))
            if var=='P68' and ref=='fixed_X':
                intervals.append(dict(base,metric='fixed_P68_gain_pct',estimate=100*(1-t/x),**quantile(100*(1-ratio(v,w)))))


def controls(g,root):
    """Check proposed relinks against saved externally identified panels. No stellar PM selection."""
    signed=g.loc[g.patch,'new_physical_id']
    assert signed.notna().all() and signed.is_unique
    tr=root/'v2.28'
    out={}
    for k,path,key in [('gaia',tr/'gaia/private_gaia.parquet','physical_id'),
          ('stellar',tr/'stellar/private_stars.parquet','physical_id'),
          ('motion',root/'v2.23/private_motion.parquet','ground_id')]:
        if k=='gaia':ticket=json.loads(path.with_suffix('.json').read_bytes())['private_hash']
        if k=='stellar':ticket=json.loads((path.parent/'science.json').read_bytes())['files'][path.name]
        if k=='motion':ticket='211a925d30203fa90353fbc5577e39833510a0df17f84c69c66b9fa709ded7f3'
        assert sha(path)==ticket
        frame=pd.read_parquet(path,columns=[key]+(['use'] if k=='stellar' else []),use_threads=False)
        for tag,f in (frame.groupby('use') if k=='stellar' else [(k,frame)]):
            ids=f[key].dropna().unique()
            selected=signed.isin(ids)
            out[k+'_'+str(tag)]=dict(rows=len(f),distinct_indexed=len(ids),link_overlap=int(selected.sum()),
               near_alternative=int(g.loc[g.new_d.le(.5),'new_physical_id'].isin(ids).sum()),
               added_motion=0,removed_motion=0)
    return out


def evaluate(g):
    flags=fields(g)
    tile=g.tile.to_numpy(int)
    assert ((tile>=0)&(tile<768)).all()
    mag=g.reference_r.to_numpy(float)
    tags=g.samp.to_numpy()
    assert np.array_equal(tags,np.where(tile%2==0,'dev','held'))
    density=pd.qcut(g.groupby('tile').q.transform('size'),4,labels=False,duplicates='drop').to_numpy()
    # Fixed external neighbours, including missed targets in the same opportunity mask.
    from scipy.spatial import cKDTree
    a,d=np.radians(g.ra.to_numpy()),np.radians(g.dec.to_numpy())
    u=np.column_stack([np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)])
    neigh=cKDTree(u).query(u,k=2)[0][:,1]<=2*np.sin(np.radians(30/3600)/2)
    del u,a,d
    rates=[]; intervals=[]; motion=[]; strata=[]
    for role in ['all','dev','held']:
        scope=(tags==role) if role!='all' else np.ones(len(g),bool)
        for band,(lo,hi) in BANDS.items():
            ix=np.flatnonzero(scope&(mag>=lo)&(mag<hi))
            assert len(ix)>0
            base=dict(role=role,band=band)
            _,block=np.unique(tile[ix],return_inverse=True)
            block=block.ravel()
            cnt=summary_counts(block,flags,ix)
            n={key:int(v.sum()) for key,v in cnt.items()}
            assert n['new_label']==n['new_label_good']+n['new_label_bad']
            assert n['neg']<=n['eligible'] and n['replay']==n['T']+n['new_label']
            if role=='all' and band in PRIOR:
                assert [n[k] for k in 'opp both onlyX onlyT none Xgood Tgood'.split()]==PRIOR[band]
            size=len(cnt['opp'])
            bag=np.random.default_rng(SEED).multinomial(size,np.ones(size)/size,DRAWS)
            resample=bag.astype(float)@np.stack(list(cnt.values()),axis=1).astype(float)
            draws=metrics(dict(zip(cnt,resample.T)))
            rr=dict(base,**n)
            for key in ('opp','T','both','eligible','new_label'):
                rr.update({key+'_'+k:v for k,v in support(cnt[key]).items()})
            point=metrics(n)
            for k,v in point.items():
                rr[k]=float(v)
                intervals.append(dict(base,metric=k,estimate=float(v),**quantile(draws[k])))
            rr['neg_one_sided_upper_pct']=100*upper(n['neg'],n['eligible']) if n['eligible'] else None
            rr['neg_per_link_upper_pct']=rr['neg_one_sided_upper_pct']*n['eligible']/n['new_label'] if n['new_label'] else None
            rr['zero_event_block_upper_pct']=100*upper(0,rr['new_label_blocks']) if rr['new_label_blocks'] else None
            rr['zero_event_link_upper_pct']=100*upper(0,n['new_label']) if n['new_label'] else None
            rr['zero_event_old_upper_pct']=100*upper(0,n['T'])
            # Delete-one sensitivity. Positive net collapses if one sky block contains all links.
            remaining=metrics({key:n[key]-v for key,v in cnt.items()})
            for k in ['delta_solved_pp','delta_good_pp','delta_tail_pp','delta_good_net_control_pp']:
                rr[k+'_delete_min']=remaining[k].min()
                rr[k+'_delete_max']=remaining[k].max()
            rates.append(rr)
            profile(g,ix,block,bag,base,motion,intervals)
            for name,levels in [('density',density),('near30',neigh.astype(int)),('quarter',np.floor(mag*4)/4)]:
                if band=='21_23':continue
                for level in np.unique(levels[ix]):
                    z=ix[levels[ix]==level]
                    this={k:int(flags[k][z].sum()) for k in
                       'opp T X both onlyX none eligible near wide neg_near neg new_label new_label_good new_label_bad Tbad onlyX_link onlyX_link_good'.split()}
                    strata.append(dict(base,by=name,level=float(level),**this,sky_blocks=len(np.unique(tile[z]))))
            print('trial',role,band,n['opp'],n['new_label'],n['neg'],flush=True)
    return dict(rates=rates,intervals=intervals,motion=motion,strata=strata)


def run():
    assert __debug__ and os.environ.get('SLURM_JOB_ID')
    os.umask(0o077)
    root=Path(os.environ['b'])
    out=root/'v2.29/public'
    src=root/'v2.29/attr/classified.parquet'
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    started=time.monotonic()
    source=sha(src)
    assert sha(root/'v2.27/release.json')==PIN
    cols='q tile ra dec reference_r samp X T E N xiao_pm_e xiao_pm_n external new_E new_N new_d new_physical_id patch delta_ok neg negnear wide denied changed was_occupied'.split()
    g=pd.read_parquet(src,columns=cols,use_threads=False)
    assert g.q.is_unique and len(g)==sum(x[0] for x in PRIOR.values())
    check=controls(g,root)
    label=evaluate(g)
    assert source==sha(src)
    meta=dict(trial='Spectroscopic identity metadata links only. T measurements frozen before and after.',
        source='v2.27 T + v2.28 historical spectral census, signed release '+PIN,
        controls=check,seed=SEED,replicates=DRAWS,bands=BANDS,
        assignment='External spectroscopic ICRS positions, HEALPix RING NSIDE=8, even dev, odd held. all includes both. External reference_r mag, half-open, no new extinction correction. 21_23 is the union of 21 and 22.',
        units='E=mu_alpha* and N=mu_delta at J2015.5 in mas/yr. QSO truth zero. _pp rate or rate difference in percentage points, _pct in percent. Strict tail hypot(E,N)>20. Null = not applicable or insufficient support.',
        rates='opp includes missing. X/T are old solution flags. good/bad=at most/greater than 20 among available. replay=unchanged T plus new_label. onlyX_link and none_link refer to prior opportunity cells. new_* transitions concern only X with new link. Xin_Tout denotes prior X at most 20 and T above 20. T_of_Xgood means common with T good, irrespective of X tail, analogously for bad. old_close_disagreement is a warning, not a reassignment. Occupied and denied rows retained in classification.',
        chance='eligible=(no T and external key null). neg and neg_near computed on eligible only after shifting east 10 arcsec. neg uses full identity gates. Ratio neg_to_label_pct is a chance proxy, not contamination truth. delta_good_net_control_pp subtracts every control from the good increment for sensitivity. Negative controls do not alter the denominator or production. wide is 1 arcsec sensitivity only.',
        support='blocks/effective/max_share summarize counts by RING8. delete_min/max remove one external sky block at a time. Upper percentages are one-sided 95% binomial exact limits under iid assumptions. neg_per_link_upper_pct scales this control rate to label count. zero_event_* are detection limits at zero observed failures, not evidence that errors vanish. No external control proves every new ID.',
        intervals='Same external blocks resampled jointly within each role and band, with replacement. Empirical linear quantiles .025/.975, .95 one-sided, .00625/.99375 simultaneous for two main magnitude bins x EN per statistic only. Valid gives finite draws. Suppress intervals with fewer than 95% valid.',
        motion='fixed_X, fixed_T and fixed_T_replay use old both identities. added_label covers all relinks, added_label_X/T only relinks in old onlyX. replay_pair_X/T includes old both plus onlyX_link. E/N are signed medians. P68/P95 radial errors from zero, central after removing component medians, NMAD uses 1.4826, rho Pearson. PM moments hidden when n<30. T_minus_X subtracts the paired statistics. Gain 100*(1-T/X). Bootstrap CIs available for fixed medians, radial P68, paired changes and added_label. No new measurement claimed.',
        strata='Repeated margins, do not sum different by keys. density = quartile of total external opportunity count per occupied RING8 cell, weighted by parent row count, 0 lowest. near30=another external opportunity within 30 arcsec (not all field stars). quarter is lower edge of a 0.25 mag bin.',
        controls_note='Pre-existing signed Gaia and historical stellar panels and high-speed ground links. Compare their non-null unique ground IDs to patch and to any external nearest candidate within 0.5 arcsec. No membership, alias or fit changes. No inference on unregistered stars or neighbours.')
    for tag,rows in label.items():
        p=out/('01_attrition_trial_'+tag+'.csv')
        v=pd.DataFrame(rows).to_csv(index=False,na_rep='')
        if p.exists():assert p.read_text()==v
        else:
            with p.open('x') as fp:fp.write(v)
    p=out/'01_attrition_trial.json'
    content=json.dumps(clean(meta),allow_nan=False,sort_keys=True,indent=2)+'\n'
    if p.exists():assert p.read_text()==content
    else:
        with p.open('x') as fp:fp.write(content)
    print('P1 trial done',check,round(time.monotonic()-started,1),flush=True)


if __name__=='__main__':run()
