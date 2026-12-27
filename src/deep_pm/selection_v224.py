"""Frozen selection and composition checks. Does not fit corrections or write the release."""
from pathlib import Path
import os
import gc
import time
import numpy as np
import pandas as pd
import healpy as hp
from .io import digest, read_summary, save_json
from . import accept_quality_v223 as q

CUTS = ('mag', 'sd6', 'star', 'isolation', 'no_reference', 'span', 'error')
BIN = {'bright':(-np.inf,20), '20':(20,21), '21':(21,22), '22':(22,23), '23':(23,23.5)}
COHORT = "a.scan_zone=3 and a.mode='joint_multi_epoch'"
START = time.monotonic()


def log(*x):
    print(round(time.monotonic()-START, 1), *x, flush=True)


def setup(g):
    for ns in (16, 32):
        g['sky'+str(ns)] = hp.ang2pix(ns, g.ra_deg.to_numpy(), g.dec_deg.to_numpy(), lonlat=True).astype(np.int32)
    for k in ('run','night','cam','bands','role','dominant_group'):
        if k in g:
            g[k] = g[k].astype('category')
    assert g.draw.is_unique and (g.passes.eq(127)==g.high_quality).all()
    return g


def weighted(x, w, E):
    w = np.asarray(w, float)
    w = w/w.sum()
    def quant(y, p=.5):
        k = np.argsort(y)
        return y[k[np.searchsorted(w[k].cumsum(),p)]]
    v=np.array([quant(y) for y in x.T])
    mag=np.hypot(*x.T)
    ok=(E[0]*E[2]-E[1]**2)>0
    z=dict(ess=1/(w@w), maximum=w.max(), mean=w@x, median=v,
           nmad=[1.4826*quant(abs(y)) for y in (x-v).T],
           p=quant(mag,[.68,.9,.95]), centered=quant(np.hypot(*(x-v).T),[.68,.9,.95]),
           tail=w@(mag>20),invalid=(~ok).sum())
    if ok.all():
        ve,c,vn=E
        e,n=x.T
        d=(vn*e**2+ve*n**2-2*c*e*n)/(ve*vn-c**2)
        z.update(axis=[[w@(abs(y)<=1),w@(abs(y)<=2),w@(abs(y)>3)]
                       for y in (e/np.sqrt(ve),n/np.sqrt(vn))],
                 ellipse=[w@(d<=-2*np.log1p(-p)) for p in (.68,.95)])
    return z


def jk(g, other=None):
    """Medians and optionally their paired changes, deleting the same group in both panels."""
    x = q.state(g)
    y = q.state(other) if other is not None else None
    v = np.median(x, 0)
    if y is not None:
        v = v-np.median(y, 0)
    out = dict(value=v)
    valid = []
    for name in ('sky16','run','night'):
        a = g[name].to_numpy()
        b = other[name].to_numpy() if y is not None else None
        codes, keys = pd.factorize(np.concatenate([a,b]) if y is not None else a)
        size = len(keys)
        block = dict(groups=size, missing=(codes<0).sum())
        out[name] = block
        if block['missing'] or size<5:
            continue
        def leave(tgt, code, suffix):
            count = np.bincount(code, minlength=size)
            block['max'+suffix] = count.max()/len(tgt)
            block['ess'+suffix] = len(tgt)**2 / np.square(count.astype(float)).sum()
            block['used'+suffix] = (count>0).sum()
            if block['used'+suffix] < 5:
                return
            return np.stack([q.deleted_quantile(z,code,count,.5) for z in tgt.T], 1)
        r = leave(x,codes[:len(a)],'')
        if r is None:
            continue
        if y is not None:
            s = leave(y,codes[len(a):],'_other')
            if s is None:
                continue
            r -= s
        bound = q.bounds(v,r)
        block.update(ci=bound, max_delta=np.abs(r-v).max(0))
        valid.append(bound)
    if len(valid)==3:
        out['envelope']=np.stack([np.min(valid,0)[0],np.max(valid,0)[1]])
    if other is None and any(out[k]['missing'] for k in ('run','night')):
        h=g.dropna(subset=['run','night'])
        if len(h)>=10:
            out['available']=dict(n=len(h),**jk(h))
    return out


def panel(g,full=False):
    if len(g)<10:
        return dict(n=len(g))
    x = q.state(g)
    m = q.numbers(x)
    m['axis_ci']=jk(g)
    if full:
        E=[g[c].to_numpy(dtype=float,na_value=np.nan) for c in ('ve','cen','vn')]
        m['E0']=q.errors(x, *E)
        m['r_q']=np.percentile(g.r.to_numpy(dtype=float,na_value=np.nan),[10,50,90])
        m['trim10']=np.mean(np.sort(x,axis=0)[len(x)//10:len(x)-len(x)//10],axis=0)
        m['sky_equal']=weighted(x, 1/np.bincount(g.sky32)[g.sky32], E)
        m['e0_weight']=weighted(x, 1/(g.ve+g.vn).to_numpy(float), E)
        m['centered']=np.percentile(np.hypot(*(x-m['median']).T),[68,90,95])
        m['component']={str(i):q.numbers(q.state(g[g.component==i])) for i in range(4)}
    return m


def stages(g):
    flags = g.passes.to_numpy(int)
    out = {}
    for kind in ('prefix', 'withdraw'):
        rows = []
        for i,name in enumerate(CUTS):
            bit = 1<<i
            prev = (bit-1) if kind=='prefix' else (127^bit)
            base = g[flags&prev==prev]
            kept = g[flags&(prev|bit)==prev|bit]
            lost = g[(flags&prev==prev)&(flags&bit==0)]
            assert len(kept)+len(lost)==len(base)
            row = dict(cut=name,base=len(base),passed=panel(kept),failed=panel(lost))
            if len(kept)>=10:
                row['delta_pass_minus_base']=jk(kept,base)
            rows.append(row)
        out[kind]=rows
    keep=g[g.high_quality]
    if len(keep)>=10:
        out['full_minus_all']=jk(keep,g)
    return out


def counts(g):
    layers=dict(n=len(g),confirmed=g.confirmed.sum(),trained=g.trained.sum(),
                ref_used=g.reference_used.sum(),held=g.held.sum(),no_mag=g.r.isna().sum(),
                no_spec_mag=g.spec_r.isna().sum(), recommended=g.high_quality.sum(),
                train_and_confirm=(g.trained&g.confirmed).sum(),
                train_and_ref=(g.trained&g.reference_used).sum(),
                confirmed_and_ref=(g.confirmed&g.reference_used).sum())
    assert not layers['train_and_confirm']
    m=np.searchsorted(q.EDGES,g.r.to_numpy(dtype=float,na_value=np.nan),side='right')-1
    s=np.searchsorted(q.EDGES,g.spec_r.to_numpy(dtype=float,na_value=np.nan),side='right')-1
    m[g.r.isna()]=6
    s[g.spec_r.isna()]=6
    layers['confusion']=np.bincount(m*7+s,minlength=49).reshape((7,7))
    layers['role_cross']=[
        dict(zip(['trained','confirmed','reference','held','hq'],[None if pd.isna(k) else k for k in keys]),n=len(sub))
        for keys,sub in g.groupby(['trained','confirmed','reference_used','held','high_quality'],
                                   observed=True,dropna=False)]
    layers['spec_r']={}
    for label, (lo,hi) in BIN.items():
        a=g[g.spec_r.ge(lo)&g.spec_r.lt(hi)]
        b=a[a.r.ge(lo)&a.r.lt(hi)]
        layers['spec_r'][label]=dict(spectral=panel(a),both=q.numbers(q.state(b)))
    return layers


def bins(g):
    m=g.r.to_numpy(dtype=float,na_value=np.nan)
    return {label:panel(g[(m>=lo)&(m<hi)],full=True) for label,(lo,hi) in BIN.items()}


def trends(g):
    out={}
    specs={'r':np.arange(16,23.51,.5),'obs_gi':np.arange(-1,4.01,.5),'star':np.arange(0,1.001,.1)}
    for k,edges in specs.items():
        a=g[k].to_numpy(dtype=float,na_value=np.nan)
        values=[]
        for lo,hi in zip(edges,edges[1:]):
            ok=(a>=lo)&((a<=hi) if k=='star' and hi>=1 else (a<hi))
            z=panel(g[ok])
            row=dict(lo=lo,hi=hi,n=z['n'])
            if z['n']>=10:
                row.update(med=z['median'],nmad=z['nmad'],ci=z['axis_ci'].get('envelope'))
            values.append(row)
        out[k]=values
    return out


def equal_support(g, keys, labels):
    """Hash-ranked equal-sized samples in each common stratum. Targets never ranked by motion."""
    frame=g.dropna(subset=keys).copy()
    if not len(frame):
        return frame
    by = frame.groupby(keys+['which'],observed=True,sort=False)
    n=by['draw'].transform('size')
    nmin=n.groupby([frame[k] for k in keys],observed=True,sort=False).transform('min')
    howmany=frame.groupby(keys,observed=True,sort=False).which.transform('nunique')
    # DuckDB unsigned draw can exceed the float mantissa. Sort as integers before cumcount.
    mask=(howmany==len(labels))
    candidate=frame[mask].sort_values('draw',kind='stable')
    rank=candidate.groupby(keys+['which'],observed=True,sort=False).cumcount()
    return candidate.loc[rank<nmin.loc[candidate.index]]


def design(g):
    return g.assign(frac=(g.r%1)*2//1, offset=g.r%1, gi=np.floor(g.obs_gi),
                    baseline=np.floor(g.span_years/5),repeat=g.sdss_runs>1)


def smd(g, left, right):
    out={}
    for key in ['offset','obs_gi','span_years','repeat','pointlike','star','k']:
        x=[g.loc[g.which==k,key].dropna().to_numpy(float) for k in (left,right)]
        if min(map(len,x))<2:
            continue
        diff=x[0].mean()-x[1].mean()
        scale=np.sqrt(.5*(x[0].var()+x[1].var()))
        out[key]=dict(n=list(map(len,x)),delta=diff,smd=diff/scale if scale>0 else None)
    return out


def measure(g, labels):
    k=len(labels)
    out={'n':[int((g.which==x).sum()) for x in labels]}
    if min(out['n'])<10:
        return out
    out['smd']=[smd(g,*labels[i:i+2]) for i in range(0,k,2)]
    if k==4:
        out['smd_class']=[smd(g,labels[i],labels[i+2]) for i in (0,1)]
    by = g.groupby(['sky32','which'],observed=True)[['pm_e','pm_n']]
    tot=by.size().unstack().reindex(columns=labels)
    med=by.median().unstack()
    for threshold in (1,10):
        ok=tot.index[(tot>=threshold).all(axis=1)]
        entry=dict(cells=len(ok),counts=tot.loc[ok,labels].sum().to_numpy(int))
        out['ge'+str(threshold)]=entry
        if len(ok)<5 or entry['counts'].min()<10:
            continue
        means=np.stack([med.loc[ok,[(c,label) for c in ('pm_e','pm_n')]].to_numpy() for label in labels],axis=1)
        effect=means[:,1]-means[:,0]
        if k==4:
            effect-=means[:,3]-means[:,2]
        val=effect.mean(0)
        group=hp.ang2pix(8,*hp.pix2ang(32,ok.to_numpy(int)))
        entry.update(value=val,groups=len(np.unique(group)))
        if entry['groups']>=5:
            deleted=np.array([effect[group!=s].mean(0) for s in np.unique(group)])
            entry['ci']=q.bounds(val,deleted)
        if k==4:
            v=means.transpose(1,0,2)
            entry['rms']=[np.sqrt(np.square(p).sum(1).mean()) for p in
                      [v[1], v[1]-v[0], v[1]-v[2], v[1]-v[3]]]
            entry['rms_held_change']=entry['rms'][-1]-entry['rms'][0]
    return out


def composition(g, stages, labels):
    out={'seen':measure(g,labels)}
    if not len(g):return out
    for name,keys in stages.items():
        h=equal_support(g,keys,labels)
        out[name]=measure(h,labels)
        if len(h):
            grouped=h.groupby('sky32').size()
            for th in (1,10):
                pixels=grouped.index[grouped>=th*len(labels)]
                out[name]['before_'+str(th)]=measure(g.loc[g.sky32.isin(pixels)],labels) if len(pixels) else None
    return out


def matching(d):
    a=['sky32','frac']
    b=a+['gi']
    c=b+['baseline','repeat']
    steps=dict(effective=['sky32'],mag=a,colour=b,time=c,camera=c+['cam'],
               bands=c+['cam','bands'],shape=c+['cam','bands','pointlike'],
               scan=['sky32','run'],night=['sky32','night'],same_pair=['sky32','run','night'])
    g=design(d).reset_index(drop=True)
    g['which']=(2*(~g.spec).astype(int)+g.r.ge(22).astype(int))
    log('design',len(g))
    return dict(qso=composition(g[g.spec],dict(list(steps.items())[:7]),[0,1]),
                galaxies=composition(g[~g.spec],dict(list(steps.items())[:7]),[2,3]),
                both=composition(g,steps,[0,1,2,3]))


def admitted(g):
    d=g.copy()
    d['which']=d.high_quality.astype(int)
    d=design(d).reset_index(drop=True)
    return composition(d,dict(equal=['sky32'],matched=['sky32','frac','gi','baseline','repeat','pointlike']),[0,1])


def cohort(s):
    z=s.loc[s.confirmed & ~s.trained]
    assert len(z)==122127 and len(s)==2325668
    out=dict(all=counts(s),confirmation=counts(z))
    assert s.loc[s.r.between(21,23,inclusive='left'),'high_quality'].sum()==501635
    for name,g in [('all',s),('confirmation',z)]:
        rows=dict(main=bins(g),recommended=bins(g[g.high_quality]),
                  non_train_non_ref=bins(g[~g.trained & ~g.reference_used & ~g.held]))
        if name=='confirmation':
            rows['trend']=dict(all=trends(g),recommended=trends(g[g.high_quality]))
            rows['conditions']={lo:{'all':trends(g[(g.r>=lo)&(g.r<lo+1)]),'recommended':trends(g[(g.r>=lo)&(g.r<lo+1)&g.high_quality])} for lo in (21,22)}
            rows['flow']={}
            for lo in (21,22):
                a=g.loc[g.r.ge(lo)&g.r.lt(lo+1)]
                counts2=pd.crosstab(a.pointlike,a.k.gt(0)).reindex(index=[False,True],columns=[False,True],fill_value=0)
                rows['flow'][lo]=dict(stages=stages(a),balance=admitted(a),point_by_k=counts2.to_numpy())
        out[name]['bins']=rows
    v=out['confirmation']['bins']['main']['22']
    np.testing.assert_allclose(v['axis_ci']['envelope'],[[-.390,.144],[-.161,.397]],atol=.00051)
    return out


def members_view(db, p, label):
    db.read_parquet(str(p)).create_view(label, replace=True)


def public_cells(data):
    def roster(g):
        return set.intersection(*[set(np.asarray(g[k]['pixels'])[:,0].astype(int)) for k in ('21','22')])
    cells=sorted(roster(data[0]['confirmations']) & roster(data[1]['all']))
    assert len(cells)==611
    return cells


def cache(d, tag, stamp, f):
    """Resume reviewed aggregates, including a rerun after OOM without rescanning all bins."""
    import inspect,hashlib
    shared=[setup]
    if tag=='spectrum':
        shared.extend([cohort,bins,counts,trends,stages,weighted,jk,panel,admitted])
    if tag.startswith('held_'):shared.extend([panel,weighted,jk])
    if tag in ('matching','spectrum','published'):
        shared.extend([equal_support,design,smd,measure,composition])
    if tag=='published':shared.append(historical)
    if tag=='matching':shared.extend([balance_sample,matching])
    if tag=='origin':shared.extend([origin_audit,deletes])
    source=''.join(map(inspect.getsource,shared+[science,private_inputs]))+repr((CUTS,BIN,COHORT))
    sig=hashlib.sha256(source.encode()).hexdigest()
    stamp=dict(stamp,stage=sig)
    p=d/('selection_'+tag+'_'+sig[:12]+'.json')
    if not p.exists():
        v=f()
        save_json(p,dict(stamp=stamp,value=q.clean(v)))
    a=read_summary(p)
    assert a['stamp']==stamp, 'stale selection stage '+tag
    log(tag,'sealed')
    return a['value']


def validate(x,y):
    assert x['n']==y['n'],(x['n'],y['n'])
    if x['n']>=10:
        for k in ('mean','median','nmad','p'):
            np.testing.assert_allclose(x[k],y[k],rtol=1e-7,atol=1e-8)
        if 'axis_ci' in y and 'envelope' in y['axis_ci']:
            np.testing.assert_allclose(x['axis_ci']['envelope'],y['axis_ci']['envelope'],rtol=1e-7,atol=1e-8)


def private_inputs(db,d,root):
    prev=root/'v2.23'
    paths=dict(frozen=prev/'private_quality_frozen.parquet', idx=d/'private_index.parquet',
               roster=d/'private_roles.parquet')
    stamp={k:digest(p) for k,p in paths.items()}
    stamp['quality_code']=digest(Path(q.__file__))

    assert stamp['frozen']==read_summary(prev/'quality_join.json')['sha']
    for k,path in paths.items():
        members_view(db,path,k)
    totals=db.execute(f"""select count(*),count(distinct physical_id),count_if(high_quality<>(passes=127)),
        count_if(spec and confirmed and trained),count_if(held and not spec),
        count_if(spec and r>=21 and r<23 and high_quality),count_if(spec and confirmed)
        from frozen a where {COHORT}""").fetchone()
    assert totals[0]==totals[1] and totals[2:]==(0,0,13490423,501635,122127),totals
    db.execute(f"""create view field as select a.draw,a.physical_id,a.spec,a.trained,a.confirmed,a.spec_r,
        a.high_quality,a.passes,a.pm_e,a.pm_n,a.r,a.ve,a.vn,a.cen,a.ra_deg,a.dec_deg,a.held,
        a.pointlike,a.k,a.run,a.night,a.sdss_runs,a.span_years,a.component,a.obs_gi,
        i.star,i.cam,i.bands,i.reference_used,i.l,i.m,i.n_core,i.origin,
        (i.status='finite' and i.primary_sample and not i.bad and i.high_quality=a.high_quality
         and i.passes=a.passes and i.pm_e=a.pm_e and i.pm_n=a.pm_n and i.r is not distinct from a.r) as ok
        from frozen a join idx i using (physical_id) where {COHORT}""")
    b=db.execute('select count(*),count_if(not coalesce(ok,false)) from field').fetchone()
    assert b==(totals[0],0), (b,totals)
    log('static identities',totals,b)
    return stamp


def replay(db, ref):
    # Independent SQL medians, no persisted combined science table.
    for name, wh in [('all','spec'),('confirmation','spec and confirmed and not trained')]:
        for k,(lo,hi) in BIN.items():
            row=db.execute(f"""select count(*),median(pm_e),median(pm_n) from field
                where {wh} and passes=127 and r>=? and r<?""",[lo,hi]).fetchone()
            expected=ref[name]['bins']['recommended'][k]
            assert row[0]==expected['n']
            if row[0]>=10:
                np.testing.assert_allclose(row[1:],expected['median'],atol=1e-8)
    log('SELECT_REPLAY_OK')


def balance_sample(db,cells):
    # PM is never used to assign a development role. All quantities here are conditioned
    # on the 611 published common cells, with a disjoint development QSO panel.
    cols="""a.draw,a.spec,a.pm_e,a.pm_n,a.r,a.ra_deg,a.dec_deg,a.passes,a.high_quality,
            a.pointlike,a.run,a.night,a.sdss_runs,a.span_years,a.obs_gi,
            a.star,a.cam,a.bands,a.k"""
    sub=db.sql(f"""select {cols} from field a inner join
           (select physical_id from roster where role='dev' and not reserve) b using(physical_id)
           where a.r>=21 and a.r<23 and not a.reference_used
             and ((a.spec and not a.confirmed and not a.trained and not a.held)
                  or (a.held and not a.spec))""").df()
    sub=setup(sub)
    sample=sub[sub.sky32.isin(cells)].copy()
    del sub
    assert sample.draw.is_unique
    log('development matching', len(sample),sample.spec.sum())
    return matching(sample)


def historical(db,cells):
    """Historical panels only: support counts for recommended QSO, equal-control noise contrast."""
    h=db.sql(f"""select draw,ra_deg,dec_deg,r,pm_e,pm_n,spec,passes,high_quality,
         confirmed,pointlike,k,obs_gi,span_years,sdss_runs,star from idx a
         where {COHORT} and status='finite' and r>=21 and r<23 and (confirmed or (held and not spec))""").df()
    h=setup(h)
    h=h[h.sky32.isin(cells)].copy()
    h['which']=2*(~h.spec).astype(int)+h.r.ge(22).astype(int)
    v=design(h)
    labels=[0,1,2,3]
    a=measure(v,labels)
    np.testing.assert_array_equal(a['ge10']['counts'],[28284,21441,989970,23859])
    np.testing.assert_allclose(a['ge10']['value'],[.238141,.766618],atol=.000005)
    return dict(raw=a, recommended=measure(v[(~v.spec)|v.high_quality],labels),
                equal_n=measure(equal_support(v,['sky32'],labels),labels))


def deletes(h,group):
    """Membership may be non-disjoint. Remove a physical group and *every* contributor."""
    from collections import defaultdict
    ids=defaultdict(set)
    z=q.state(h)
    for row,groups in enumerate(h[group]):
        for k in set(groups):
            ids[k].add(row)
    counts=np.array(list(map(len,ids.values())))
    out=dict(groups=len(ids),n=len(h),links=int(counts.sum()),missing=int(sum(not len(k) for k in h[group])))
    if len(h)<10 or not len(ids):return out
    out.update(concentration=max(counts)/len(h),ess=counts.sum()**2/np.sum(counts.astype(float)**2))
    if len(ids)<5 or max(counts)==len(h):return out
    m=np.median(z,0)
    deleted=np.array([np.median(np.delete(z,list(k),axis=0),axis=0) for k in ids.values()])
    out.update(median=m,max_abs_shift=np.abs(deleted-m).max(0),
               omit_range=[deleted.min(0),deleted.max(0)],sensitivity=q.bounds(m,deleted))
    return out


def origin_audit(db,root):
    """Read-only historical complete member panel. Never pass constituent IDs to the public file."""
    from .catalogue_v223 import Catalogue,verified
    from .unified_selection_v27 import observing_night
    frame=db.sql("""with allowed as (select origin from idx where primary_sample and r>=21 and r<23
          and confirmed and key_id>=0 group by 1 having count(*)>=40 order by hash(origin,224),origin limit 24),
        pick as (select physical_id,key_id,origin,status,component,draw,coalesce(confirmed,false) as confirmed,pm_e,pm_n,r,ra_deg,dec_deg
          from idx semi join allowed using(origin)
          where primary_sample and r>=21 and r<23 and key_id>=0 and (confirmed or (held and not spec))
          qualify coalesce(confirmed,false) or row_number() over(partition by origin,coalesce(confirmed,false) order by draw)<=256)
        select * from pick order by draw""").df()
    if not len(frame):
        return dict(n=0)
    with Catalogue(root/'v2.23/release.json') as cat:
        h=cat.details(frame)
    np.testing.assert_allclose(h[['pm_e','pm_n']],h[['native_e','native_n']])
    assert all(len(k)==len(g) for k,g in zip(h.fit_ids,h.groups))
    det=h.fit_ids.explode()
    assert not det.isna().any() and det.is_unique
    path=root/'v2.10/active/times.parquet'
    tm=pd.read_parquet(verified(path,read_summary(path.with_name('exposures.json'))['sha']))
    tm=tm.rename(columns={'group':'expname','tt':'observation_time'})
    tm=tm[tm.expname.isin(set(h.groups.explode()))].copy()
    tm['night']=observing_night(tm.assign(survey='NSC',exposure_id=tm.expname))
    lookup=tm.dropna(subset=['night']).set_index('expname').night.to_dict()
    h['early']=[[k for k in g if k.startswith('SDSS:')] for g in h.groups]
    h['late']=[[k for k in g if not k.startswith('SDSS:')] for g in h.groups]
    h['night']=[[lookup[k] for k in g if k in lookup] for g in h.late]
    h['large']=[[k] for k in hp.ang2pix(8,h.ra_deg.to_numpy(),h.dec_deg.to_numpy(),lonlat=True)]
    out=dict(n=len(h),confirmed=h.confirmed.sum(),origins=h.origin.nunique(),members=len(det),
             repeated=det.duplicated().sum(),missing_nights=sum(map(len,h.late))-sum(map(len,h.night)))
    for name,g in [('Q',h[h.confirmed]),('G',h[~h.confirmed])]:
        out[name]={}
        for lo in (21,22):
            a=g[g.r.ge(lo)&g.r.lt(lo+1)]
            v={col:deletes(a,col) for col in ('early','late','night','large')}
            v['photometry']=[]
            for src,s in a.groupby('magnitude_source',dropna=False):
                errors=s.magnitude_error_median.dropna().to_numpy(float)
                v['photometry'].append(dict(source=str(src),n=len(s),errors=len(errors),
                        p=np.percentile(errors,[10,50,90]) if len(errors)>=10 else None))
            out[name][lo]=v
    return out



def correction_usage(db,root):
    """Count direct correction support only, keeping delivered motion and scores closed."""
    db.read_parquet(str(root/'v2.23/index/*.parquet')).create_view('release223')
    out={}
    expr="""case when r is null then 'missing' when r<20 then 'bright'
            when r<21 then '20' when r<22 then '21' when r<23 then '22' else '23' end as mag,
            high_quality,pointlike,k>0 as k_positive,count(*) as n,
            sum(nfit)::bigint as detections,sum(n_core)::bigint as core,
            count_if(n_core>0) as has_core,""" + ','.join(
            f"count_if({k}>0) as has_{k},count_if({k}=n_core and n_core>0) as full_{k},"
            f"sum({k})::bigint as times_{k}" for k in 'klm')
    for name,source in [('parent','release223'),('validations','idx')]:
        cols="case when confirmed then 'confirmed' when spec then 'other_spec' else 'galaxy' end as population," if name=='validations' else ''
        where="and (spec or held)" if name=='validations' else ''
        frame=db.sql(f"""select {cols} {expr} from {source}
                      where primary_sample and status='finite' {where} group by all order by all""").df()
        out[name]=frame.astype(object).where(frame.notna(),None).to_dict('records')
        if name=='parent':
            assert frame.n.sum()==262680024
            assert frame.loc[frame.mag.isin(['21','22'])&frame.high_quality,'n'].sum()==23542832
        else:
            h=frame[(frame.population=='confirmed')&(frame.mag=='22')]
            assert h.n.sum()==27488 and h.has_k.sum()==22485 and h[h.pointlike].n.sum()==16626
    return out



def science(db,d,root,stamp):
    data=[read_summary(root/'v2.23'/('quality_'+k+'.json'))['data'] for k in ('qso','held')]
    cells=public_cells(data)
    def spectroscopic():
        g=setup(db.sql('select * exclude(physical_id,origin) from field where spec').df())
        log('spectrum panel',len(g))
        return cohort(g)
    results=cache(d,'spectrum',stamp,spectroscopic)
    for label,orig in [('all','all'),('confirmation','confirmations')]:
        for k in BIN:
            known=data[0][orig][k]
            validate(results[label]['bins']['main'][k],known)
            validate(results[label]['bins']['recommended'][k],known['layers']['high_quality'])
    gc.collect()
    def held_bin(lo,hi):
        g=setup(db.execute(f"""select draw, high_quality,passes, pm_e,pm_n,ve,vn,cen,r,
                     ra_deg,dec_deg,component,run,night from frozen a where {COHORT}
                    and a.held and not a.spec and a.r>=? and a.r<?""",[lo,hi]).df())
        log('held',lo,len(g))
        return dict(main=panel(g,True),recommended=panel(g[g.high_quality],True))
    results['galaxies']={}
    for label,(lo,hi) in BIN.items():
        v=cache(d,'held_'+label,stamp,lambda:held_bin(lo,hi))
        validate(v['main'],data[1]['all'][label])
        results['galaxies'][label]=v
        gc.collect()
    results['historical_cells']=cache(d,'published',stamp,lambda:historical(db,cells))
    results['members']=cache(d,'origin',stamp,lambda:origin_audit(db,root))
    results['support']=cache(d,'support',stamp,lambda:correction_usage(db,root))
    results['matching']=cache(d,'matching',stamp,lambda:balance_sample(db,cells))
    return results


def run(root,check=False):
    import duckdb
    d=root/'v2.24'
    output=d/'public/selection.json'
    with duckdb.connect() as db:
        db.execute("set threads=8; set memory_limit='9GiB';set preserve_insertion_order=false;set max_temp_directory_size='8GiB'")
        db.execute("set temp_directory=?",[os.environ['TMPDIR']])
        stamp=private_inputs(db,d,root)
        if check or output.exists():
            rec=read_summary(output)
            assert stamp==rec['inputs']
            assert rec['source']==digest(Path(__file__))
            replay(db,rec['results'])
            return
        results=science(db,d,root,stamp)
        save_json(output,dict(inputs=stamp,source=digest(Path(__file__)),results=q.clean(results)))
        log('SELECT_OK',digest(output))


if __name__=='__main__':
    import sys
    assert __debug__ and os.environ.get('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion',sys.argv[1:]==['check'])

