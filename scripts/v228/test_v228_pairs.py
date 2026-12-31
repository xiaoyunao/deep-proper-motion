"""Private-free regression of rank removal, covariances, shared draws and north diagnostics."""
import json
import numpy as np
import pandas as pd
import os,sys,hashlib,argparse
from pathlib import Path
if __name__=='__main__' and '--audit' in sys.argv:
    v=None
else:
    import v228_pairs as v


def panel(n=1400):
    rng=np.random.default_rng(228)
    x=rng.normal(size=n)
    fresh=rng.random(n)<.5
    q=pd.DataFrame(dict(physical_id=[str(i) for i in range(n)],r=rng.uniform(18,23.5,n),
        passes=rng.choice([126,125,123,63,127,127],n),pm_e=x,pm_n=x*.3,E=.5*x,N=.15*x,
        role=np.where(fresh,'test','control'),spec=True,clean_spec=True,fresh=fresh,fresh_point=fresh,
        pointlike=True,ra_deg=rng.uniform(0,360,n),dec_deg=rng.uniform(-30,60,n),runs=1,status='processed',
        sd6=True,star=.8,competition=False,reference_used=False,holdout_reference=False,held=False,
        reserve=False,trained=False,confirmed=False,seen25=False,seen26=False,b_J_deg=0.,
        ve=1.,vn=1.,en=0.,baseline=12.,obs_gi=rng.normal(size=n),nfit=5,nights=3,neff=4.,
        origin=rng.integers(0,7,n),partition=rng.integers(0,3,n),run=rng.integers(0,6,n),cam=1))
    old=q[[v.KEY,'r','passes','pm_e','pm_n','ve','vn','nfit','ra_deg','dec_deg']].copy()
    old['xiao_pm_e']=2*x
    old['xiao_pm_n']=.6*x
    old['cen']=0.
    old['night']=rng.integers(0,10,n)
    old['nsc_pm_e']=x*1.2
    old['nsc_pm_n']=x*1.6
    old['secz']=rng.uniform(1,1.6,n)
    old.loc[3,'xiao_pm_e']=np.nan
    return v.align(q,old.iloc[::-1],False)

def test_delete_rank():
    rng=np.random.default_rng(228)
    for n in (12,18,500,1011):
        z=rng.integers(-10,10,n)
        ix=rng.integers(0,8,n)
        cnt=np.bincount(ix,minlength=8)
        for p in (.5,.68):
            got=v.delete_rank(z,ix,cnt,p)
            expected=[np.quantile(z[ix!=k],p) for k,m in enumerate(cnt) if n-m>=10]
            assert np.allclose(got,expected,atol=1.e-12,rtol=0)

def test_expanded(n=1400,draws=40):
    q=panel(n)
    got=v.summarize(q,False,draws,228,True,4)
    row=got['rows']['21']
    assert np.allclose(row['paired_ci']['T_vs_X']['p68_gain_pct'],75)
    assert got['north']['fresh_faint']['bits']['sigma10']['cumulative']['all_spec']['n']==got['rows']['22']['T_first_B']['n']
    assert np.isclose(row['paired']['T']['p68'],np.quantile(np.hypot(q.E,q.N)[q.matched&q.r.ge(21)&q.r.lt(22)],.68))
    print('bytes',len(json.dumps(got,allow_nan=False)))


# Independent: the --audit path does not import the production statistics.
SIGNATURES=dict(quality='7f3e6be6c2b11354a42e03eb7a995ffd1f09764e28c8238a3d50341d239f244f',
    spectra='a0826c710787ba08618eb81b79b213f38d52d5e6e8c6147284aef6c0de9df41f',
    old='2e6ef1de7ff80f21aa1d413e766eb4b242028318579cd20aad1e89daf4f223d2',
    extra='991f1ec1fa0124676ab2ce9f1bf86bd6abdb34f3c5f0ee933a4f93830a925dd2',
    geometry='ce9663ee35e0f0e1b7d720fc3cf3cf1cbda444acfa847b223f663ef79721c609')

def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as fp:
        for b in iter(lambda:fp.read(8<<20),b''):
            h.update(b)
    return h.hexdigest()

def native(x):
    if isinstance(x,dict):
        return {str(k):native(y) for k,y in x.items()}
    if isinstance(x,(tuple,list,np.ndarray)):
        return [native(y) for y in x]
    if isinstance(x,(float,np.floating)) and not np.isfinite(x):
        return None
    if isinstance(x,np.generic):
        return x.item()
    return x

def register(db,name,path):
    db.read_parquet(str(path)).create_view(name)

def recalc(db,primary):
    db.execute('''create temp table joined as
        select q.physical_id, q.E te, q.N tn, q.passes, q.r, q.fresh_point,q.ra_deg ja,q.dec_deg jd,
        q.obs_gi, q.baseline, q.runs, q.nights, q.cam, q.pointlike,
        q.run, q.reference_used, q.clean_spec and q.role='control' and
        not(q.seen25 or q.seen26) and q.pointlike as ctrl,
        o.pm_e je, o.pm_n jn, o.xiao_pm_e xe, o.xiao_pm_n xn,
        o.pm_e=q.pm_e and o.pm_n=q.pm_n and o.r is not distinct from q.r
        and o.passes=q.passes as frozen
        from current_spec q join historical o using (physical_id)
        where o.spec and o.scan_zone=3 and o.mode='joint_multi_epoch' ''')
    n,unique,good=db.sql('select count(*),count(distinct physical_id),count_if(frozen) from joined').fetchone()
    assert n==unique==good==primary['n']
    cols=[]
    for k in ('x','j','t'):
        radius=f'sqrt({k}e*{k}e+{k}n*{k}n)'
        cols.extend((f'median({k}e)',f'median({k}n)',f'quantile_cont({radius},.68)',
                     f'quantile_cont({radius},.95)',f'count_if({radius}>20)'))
    summary=dict(n=n,distinct=unique,frozen=good,validated={})
    for label,condition in [('all','true'),('21_23','r>=21 and r<23'),('21','r>=21 and r<22'),
                            ('22','r>=22 and r<23'),('23','r>=23 and r<23.5')]:
        row=db.sql(f"""select count(*),{','.join(cols)} from joined
                where isfinite(xe) and isfinite(xn) and {condition}""").fetchone()
        target=primary['rows'][label]['paired']
        if len(row)==0 or row[0]<10:
            assert row[0]==target['n']
            continue
        want=[target['n']]
        for k in 'XJT':
            d=target[k]
            want.extend((*d['median'],d['p68'],d['p95'],d['n20']))
        np.testing.assert_allclose(row,want,atol=1e-9,rtol=0.)
        summary['validated'][label]=dict(n=row[0],max_abs_difference=np.max(np.abs(np.subtract(row,want))))
    return summary

def raw_link(db,primary):
    a=db.sql("""select count(*),count(distinct q),count(distinct external),
        count_if(not valid),count_if(not isfinite(pm_e+pm_n)),max(separation)
        from spectra""").fetchone()
    assert a[0]==a[1]==a[2] and a[3]==a[4]==0
    db.execute('''create temp table ident as select s.q::bigint iq,
        s.separation,s.ra ground_ra,s.dec ground_dec,s.reference_r spec_r,
        s.mode source_mode,s.xiao_pm_e px,s.xiao_pm_n py,
        s.nsc_pm_e nx,s.nsc_pm_n ny,s.r project_r, j.*,
        j.physical_id is not null as admitted
        from spectra s left join joined j on j.physical_id=s.external''')
    n,diff=db.sql("""select count(*), count_if((xe is distinct from px) or
        (xn is distinct from py) or (r is distinct from project_r))
        from ident where admitted""").fetchone()
    assert n==primary['n'] and diff==0
    bymode=db.sql("""select source_mode,count(*),count_if(admitted),
                        count_if(isfinite(px+py)) from ident group by 1 order by 1""").fetchall()
    return dict(rows=a[0],unique_q=a[1],unique_id=a[2],invalid=a[3],nonfinite=a[4],
                max_sep_arcsec=a[5],in_A=n,changed_legacy_labels=diff,
                by_mode_columns=['mode','n','A','X'],by_mode=bymode)

def geometry(db):
    # Median projected zenith vectors within each survey, never a refit.
    db.execute("""create temp table geom as
        with g as (
          select physical_id,
          median(zn) filter (where kind='APO/r') as sn,
          median(ze) filter (where kind='APO/r') as se,
          median(zn) filter (where kind!='APO/r') as ln,
          median(ze) filter (where kind!='APO/r') as le
          from visits where sec_z between 1 and 5 and isfinite(ze+zn)
          group by 1)
        select j.*,g.* exclude(physical_id)
        from joined j inner join g using (physical_id)""")
    result=dict(n=db.sql('select count(*) from geom').fetchone()[0],
                columns=['variable','pool','r','B','sign','n','X','T_E','T_N','J_E','J_N',
                         'X_E','X_N','matched_T_E','matched_T_N','blocks_run'],rows=[])
    for axis in ['se','sn','le','ln']:
        rows=db.sql(f"""with tab as (select *,
           case when fresh_point then 'fresh' when ctrl then 'control' else 'other' end as sample,
           case when r<21 then 'bright' when r<22 then '21' else '22' end as mag,
           passes=127 as inB, sign({axis}) as s from geom where r<23 and isfinite({axis}))
           select sample,mag,inB,s,count(*),count_if(isfinite(xe+xn)),
           median(te),median(tn),median(je),median(jn),median(xe),median(xn),
           median(te) filter(where isfinite(xe+xn)),median(tn) filter(where isfinite(xe+xn)),
           count(distinct run) from tab group by 1,2,3,4 order by 1,2,3,4""").fetchall()
        for r in rows:
            record=[axis,*r]
            if r[4]<10:
                record[7:]=[None]*9
            elif r[5]<10:
                record[11:15]=[None]*4
            result['rows'].append(record)
    return result

def coord(a,d):
    a,d=np.radians(a),np.radians(d)
    return np.column_stack([np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)])

def radial_stats(x,y):
    x,y=np.asarray(x),np.asarray(y)
    r=np.hypot(x,y)
    return dict(median=[np.median(x),np.median(y)],mean=[np.mean(x),np.mean(y)],
                p68=np.quantile(r,.68),p95=np.quantile(r,.95),tail=np.count_nonzero(r>20),
                rms_about_median=[np.sqrt(np.mean((v-np.median(v))**2)) for v in (x,y)])

def same(frame,mask):
    i=np.asarray(mask,dtype=bool)
    ok=i & frame.admitted.to_numpy()
    common=ok & np.isfinite(frame.xiao_pm_e.to_numpy()+frame.xiao_pm_n.to_numpy())
    out=dict(n=i.sum(),A=ok.sum(),XJT=common.sum(),B=(ok&frame.passes.eq(127).to_numpy()).sum())
    if out['XJT']>=10:
        for method,e,n in [('T','te','tn'),('J','je','jn'),('X','xiao_pm_e','xiao_pm_n')]:
            out[method]=radial_stats(frame[e].to_numpy()[common],frame[n].to_numpy()[common])
        out['gain_pct']=100*(1.-out['T']['p68']/out['X']['p68']) if out['X']['p68'] else None
    return out

def footprint(frame,root):
    gridfile=root/'private_opportunity.npy'
    area=json.loads((root/'area.json').read_text())
    assert sha(gridfile)==area['sha']['grid']
    grid=np.load(gridfile,allow_pickle=False)
    assert grid.shape==(64800,20,20) and grid.dtype==np.uint8
    u=np.floor(frame.ra.to_numpy()%360*20).astype(int)
    w=np.minimum(np.floor((frame.dec.to_numpy()+90)*20).astype(int),3599)
    where=grid[u//20+360*(w//20),w%20,u%20]
    # Exact area on this position mask. Indexing matches the v2.23 and v2.28 stencils.
    dec=np.arange(3600)/20.-90.
    weight=np.degrees(np.sin(np.radians(dec+.05))-np.sin(np.radians(dec)))/20.
    code=grid.reshape(180,360,20,20)
    def measure(mask):
        return ((mask.sum(axis=(1,3)).reshape(-1))*weight).sum()
    np.testing.assert_allclose(measure((code&2)==2),area['total']['scan'],atol=1e-6,rtol=0)
    return where,measure((code&11)==11),area['sha']['grid']

def opportunity(f,area):
    import healpy as hp
    where,deg2,grid_sha=footprint(f,area)
    could=(where&11)==11
    x=np.isfinite(f.xiao_pm_e.to_numpy()+f.xiao_pm_n.to_numpy())
    t=f.admitted.to_numpy()
    b=t&f.passes.eq(127).fillna(False).to_numpy(bool)
    r=f.reference_r.to_numpy(float)
    output=dict(grid_sha=grid_sha,scan_multi_deg2=deg2,
                scope='registered spectra at spectral coordinates, external r, 0.05 deg centre stencil',
                state_counts={int(a):n for a,n in zip(*np.unique(where,return_counts=True))})
    coarse=hp.ang2pix(8,f.ra.to_numpy(),f.dec.to_numpy(),lonlat=True)
    codes,inv=np.unique(coarse,return_inverse=True)
    inv=inv.reshape(-1)
    bag=np.random.default_rng(228).multinomial(len(codes),np.full(len(codes),1./len(codes)),size=2000)
    cuts=np.arange(16.,23.51,.25)
    hist=[]
    for lo,hi in zip(cuts[:-1],cuts[1:]):
        chosen=(r>=lo)&(r<hi)&could
        count=np.bincount(inv[chosen],minlength=len(codes))
        hist.append([lo,hi,chosen.sum(),(count>0).sum(),count.sum()**2/(count@count) if count.sum() else 0.,
                     (chosen&x&t).sum(),(chosen&t&~x).sum(),(chosen&x&~t).sum(),(chosen&~x&~t).sum(),
                     (chosen&b).sum()])
    output['hist_columns']=['lo','hi','n','blocks','eff','both','T_only','X_only','neither','B']
    output['hist']=hist
    for label,select in [('all',np.ones(len(f),bool)),('lt21',r<21),('21',(r>=21)&(r<22)),
                         ('22',(r>=22)&(r<23)),('23',(r>=23)&(r<23.5)),('unknown',~np.isfinite(r))]:
        table=output[label]={}
        for name,keep in [('nominal',select),('common',select&could)]:
            a=table[name]=dict(n=keep.sum(),both=(keep&x&t).sum(),only_T=(keep&t&~x).sum(),
                    only_X=(keep&x&~t).sum(),neither=(keep&~x&~t).sum(),B=(keep&b).sum())
            if a['n']<10:
                continue
            if name=='common':
                a.update(T_density=(keep&t).sum()/deg2,X_density=(keep&x).sum()/deg2)
            counts=np.bincount(inv[keep],minlength=len(codes))
            a['blocks']=(counts>0).sum()
            a['eff']=counts.sum()**2/np.sum(counts.astype(float)**2)
            if a['eff']<5:
                continue
            den=bag@counts
            if min(den)<=0:
                continue
            rates={k:bag@np.bincount(inv[keep&m],minlength=len(codes))/den
                   for k,m in [('X',x),('T',t),('B',b)]}
            rates['T_minus_X']=rates['T']-rates['X']
            a['rate95']={k:np.quantile(z,[.025,.975]) for k,z in rates.items()}
    return output

def census(db,paths,area,workers):
    from scipy.spatial import cKDTree
    # A v2.4 q column indexes the unfiltered input archive. Only the consecutive
    # row number *after* nominal filtering is used in spectral_parent(v2.6).
    old=pd.read_parquet(paths['old'],columns=['origin','q','ra','dec','reference_r','xiao_external',
                                               'xiao_pm_e','xiao_pm_n','nsc_pm_e','nsc_pm_n'])
    extra=pd.read_parquet(paths['extra'],columns=['q','ra','dec','Z','ZWARN','reference_r','xiao_external',
                                                  'xiao_pm_e','xiao_pm_n','nsc_pm_e','nsc_pm_n'])
    parent=pd.read_parquet(paths['nominal'],columns=['ra','dec','Z','prior_nominal_neighbor','isolated_target','TARGETID'])
    assert parent.TARGETID.is_unique
    assert (len(old),len(extra),len(parent))==(1756353,1306904,2986481)
    prior=parent.prior_nominal_neighbor.to_numpy(bool)
    inc=parent.loc[~prior].reset_index(drop=True)
    assert np.array_equal(inc.index[inc.isolated_target].to_numpy()+len(old),extra.q.to_numpy())
    np.testing.assert_array_equal(inc.loc[inc.isolated_target,['ra','dec','Z']].to_numpy(),extra[['ra','dec','Z']].to_numpy())
    summary=dict(v24_orig_qs_renumbered=(old.q.to_numpy()!=np.arange(len(old))).sum(),
                 matterhorn=dict(rows=len(parent),prior_1arcsec=prior.sum(),
                     ambiguous_nonprior=(~inc.isolated_target).sum(),unique_extra=len(extra)))
    del parent
    old['q']=np.arange(len(old))
    extra['origin']='Matterhorn_increment'
    sky=np.concatenate([coord(tab.ra.to_numpy(),tab.dec.to_numpy()) for tab in (old,inc)])
    cat=pd.concat((old,extra),ignore_index=True)
    assert cat.q.is_unique
    del old,inc,extra
    ground=db.sql('''select iq,ground_ra,ground_dec,separation,source_mode,px,py,nx,ny,
                admitted,passes,project_r,te,tn,je,jn,clean_first,runs,obs_gi,ja,jd
                from (select *, fresh_point as clean_first from ident)''').df()
    assert ground.iq.is_unique
    tree=cKDTree(sky)
    passed,confused,diff=0,0,0.
    for start in range(0,len(ground),200000):
        g=ground.iloc[start:start+200000]
        xyz=coord(g.ground_ra.to_numpy(),g.ground_dec.to_numpy())
        radii,i=tree.query(xyz,k=2,workers=workers)
        d=3600*np.degrees(2*np.arcsin(np.minimum(1,radii*.5)))
        passed+=np.count_nonzero((d[:,0]<=.5)&(d[:,1]-d[:,0]>.3)&(i[:,0]==g.iq.to_numpy()))
        confused+=np.count_nonzero(i[:,0]!=g.iq.to_numpy())
        diff=max(diff,np.max(np.abs(d[:,0]-g.separation.to_numpy())))
    summary['position_replay']=dict(n=len(ground),passed=passed,wrong_nearest=confused,
                      max_sep_change_arcsec=diff,scope='replay of saved candidates, not a raw rematch')
    del tree,sky
    pos=pd.Index(cat.q).get_indexer(ground.iq)
    assert np.all(pos>=0)
    for a,b in [('px','xiao_pm_e'),('py','xiao_pm_n'),('nx','nsc_pm_e'),('ny','nsc_pm_n')]:
        np.testing.assert_allclose(cat[b].to_numpy()[pos],ground[a].to_numpy(),atol=1.e-8,rtol=0.,equal_nan=True)
    gt=ground.drop(columns=['px','py','nx','ny','ground_ra','ground_dec','separation'])
    f=cat.merge(gt,how='left',left_on='q',right_on='iq',validate='1:1')
    del ground,gt,cat
    f['admitted']=f.admitted.eq(True)
    summary['plotdata']=plotdata(f)
    summary['spectral_sources']=f.origin.value_counts(dropna=False).to_dict()
    summary['flow']=dict(n=len(f),A=f.admitted.sum(),no_signed_pair=f.iq.isna().sum(),
                        other_mode=f.source_mode[~f.admitted&f.iq.notna()].value_counts(dropna=False).to_dict())
    summary['opportunity']=opportunity(f,area) if area else None
    r=f.project_r.to_numpy(float)
    z=f.Z.to_numpy(float)
    zw=f.ZWARN.to_numpy(float)
    dup=f.xiao_external.duplicated(keep=False).to_numpy() & f.xiao_external.notna().to_numpy()
    summary['duplicate_X']=dict(rows=dup.sum(),shared_id=f.xiao_external[dup].nunique(),
                          active=(dup&f.admitted).sum())
    choices={str(k):f.origin.eq(k).to_numpy() for k in sorted(f.origin.dropna().unique())}
    choices.update(z_low=z<1,z_mid=(z>=1)&(z<2),z_high=z>=2,z_missing=~np.isfinite(z),
                   zwarn0=zw==0,zwarn_pos=zw>0,distinct_X=~dup)
    for band,keep in [('all',np.ones(len(f),bool)),('bright',r<21),('21',(r>=21)&(r<22)),
                      ('22',(r>=22)&(r<23)),('joint',(r>=21)&(r<23))]:
        summary[band]={key:same(f,keep&m) for key,m in choices.items()}
    # Context only: Table replicates the cohort under two explicitly different r definitions.
    sel=f.origin.isin(['DR16Q','both']).to_numpy()
    ref=f.reference_r.to_numpy(float)
    summary['SDSS_union_nominal']=dict(n=sel.sum(),observed_project=same(f,sel&(r>16)&(r<21.5)),
                                      reference=same(f,sel&(ref>16)&(ref<21.5)))
    return summary


def plotdata(f):
    '''Histograms are suppressed below 10. Marginal statistics keep out-of-range tails.'''
    import healpy as hp
    m=f.admitted.to_numpy(bool)&np.isfinite(f.xiao_pm_e.to_numpy()+f.xiao_pm_n.to_numpy())
    j=f.loc[m]
    ring=hp.ang2pix(8,j.ja.to_numpy(),j.jd.to_numpy(),lonlat=True)
    r=j.project_r.to_numpy(float)
    runs=j.runs.to_numpy(float)
    g=j.obs_gi.to_numpy(float)
    passed=j.passes.eq(127).to_numpy(bool)
    pairs={'X':('xiao_pm_e','xiao_pm_n'),'J':('je','jn'),'T':('te','tn')}
    out=dict()
    def meta(take):
        c=np.bincount(ring[take])
        return dict(n=take.sum(),blocks=(c>0).sum(),eff=c.sum()**2/(c@c) if c.sum() else None)
    for key,sel in [('all',np.ones(len(r),bool)),('single',runs==1),('multi',runs>1),('B',passed)]:
        table=out[key]=dict(**meta(sel),rows=[])
        for lo in np.arange(16,23.5,.5):
            i=sel&(r>=lo)&(r<lo+.5)
            row=dict(lo=lo,hi=lo+.5,**meta(i))
            if i.sum()>=10:
                for k,(e,n) in pairs.items():
                    row[k]=radial_stats(j[e].to_numpy()[i],j[n].to_numpy()[i])
            table['rows'].append(row)
    for name,data,edges,steps,yes in [
        ('r',r,np.linspace(16,23.5,76),np.linspace(16,23.5,16),np.isfinite(r)),
        ('gi',g,np.linspace(-1,3,81),np.linspace(-1,3,17),(r>=21)&(r<23)&np.isfinite(g))]:
        rho=np.linspace(-40,40,101)
        hist=[]
        x=data[yes]
        for axis in ['te','tn']:
            z=np.histogram2d(x,j[axis].to_numpy()[yes],bins=[edges,rho])[0].astype(int)
            z[z<10]=0
            hist.append(z)
        table=out['density_'+name]=dict(**meta(yes),x=edges,y=rho,hist=hist,trend=[])
        for lo,hi in zip(steps[:-1],steps[1:]):
            take=yes&(data>=lo)&(data<hi)
            if take.sum()<30:
                continue
            a=dict(lo=lo,hi=hi,**meta(take))
            for k,(e,n) in pairs.items():
                p=np.column_stack((j[e].to_numpy()[take],j[n].to_numpy()[take]))
                med=np.median(p,axis=0)
                a[k]=dict(median=med,nmad=1.4826*np.median(np.abs(p-med),axis=0))
            table['trend'].append(a)
    return out

def run_audit(args):
    import duckdb
    import pyarrow as pa
    import pyarrow.parquet as pq
    if not os.getenv('SLURM_JOB_ID') or not __debug__:
        raise RuntimeError('require checked Python in approved Slurm allocation')
    b=args.root.resolve()
    args.out.resolve().relative_to((b/'v2.28').resolve())
    pa.set_cpu_count(args.workers)
    pa.set_io_thread_count(min(args.workers,4))
    paths=dict(quality=args.quality,current=args.qso_dir/'qso.parquet',
        spectra=b/'v2.9/adopted/v2.8/adoption/science/private_spectra.parquet',
        old=b/'v2.4/joint/assessment/qso/private_final_spectral_pairing.parquet',
        nominal=b/'v2.6/private_spectra/matterhorn_nominal.parquet',
        extra=b/'v2.6/private_spectra/incremental_three.parquet',
        geometry=b/'v2.12/private_confirm.parquet')
    primary=json.loads(args.pairs.read_text())
    assert not primary['pilot'] and primary['recovered_v223_check']
    hashes={k:sha(p) for k,p in paths.items() if p.is_file()}
    assert hashes['current']==primary['qso_sha256'] and hashes['quality']==primary['quality_sha256']
    report=dict(script=sha(Path(__file__)),pairs=sha(args.pairs),hashes=hashes,
                independent='DuckDB quantile_cont and explicit radius from joined signed physical IDs')
    for k,s in SIGNATURES.items():
        if k in hashes and hashes[k]!=s:
            raise ValueError('invalid input '+k)
    print('audit hashes',sorted(hashes),flush=True)
    with duckdb.connect(config={'threads':args.workers,'memory_limit':'6GB',
                                  'max_temp_directory_size':'0B'}) as db:
        register(db,'current_spec',paths['current'])
        register(db,'historical',paths['quality'])
        report['core']=recalc(db,primary)
        print('independent counts and quantiles',report['core'],flush=True)
        if 'geometry' in hashes:
            register(db,'visits',paths['geometry'])
            report['geometry']=geometry(db)
            db.execute('drop table geom')
            print('geometry rows',report['geometry']['n'],flush=True)
        if 'spectra' in hashes:
            register(db,'spectra',paths['spectra'])
            report['admission']=raw_link(db,primary)
            print('earlier admission',report['admission'],flush=True)
            db.execute('drop table joined')
            if {'old','nominal','extra'}.issubset(hashes):
                report['raw']=census(db,paths,args.area,args.workers)
                print('spectral opportunity',report['raw']['flow'],flush=True)
    with args.out.open('x') as fp:
        json.dump(native(report),fp,sort_keys=True,allow_nan=False)
        fp.write('\n')
    print('readback',sha(args.out),flush=True)

def test_independent():
    import duckdb
    q=panel()
    q['nsc_pm_e']=q.pm_e
    q['nsc_pm_n']=q.pm_n
    expected=v.summarize(q,False,0,228,False,2)
    z=q.copy()
    z['mode']='joint_multi_epoch'
    z['scan_zone']=3
    s=z.rename(columns={'physical_id':'external'})
    s['q']=np.arange(len(s))
    s['valid']=True
    s['separation']=0.1
    s['ra'],s['dec']=s.ra_deg,s.dec_deg
    s['reference_r']=s.r
    f=q[['physical_id']].copy()
    f['kind']=np.where(q.r<21,'APO/r','DECam/g')
    f['ze'],f['zn'],f['sec_z']=.5,-.2,1.2
    with duckdb.connect(config={'threads':2,'memory_limit':'6GB','max_temp_directory_size':'0B'}) as db:
        db.register('current_spec',q)
        db.register('historical',z)
        db.register('spectra',s)
        db.register('visits',f)
        recalc(db,expected)
        raw_link(db,expected)
        assert geometry(db)['n']==len(q)

if __name__=='__main__':
    if '--audit' in sys.argv:
        os.umask(0o077)
        parser=argparse.ArgumentParser()
        parser.add_argument('--audit',action='store_true')
        for k in ('qso-dir','quality','root','pairs','out','area'):
            parser.add_argument('--'+k,type=Path,required=k!='area')
        parser.add_argument('--workers',type=int,choices=range(1,9),default=4)
        run_audit(parser.parse_args())
    elif '--independent' in sys.argv:
        test_independent()
    else:
        test_delete_rank()
        test_expanded(*map(int,sys.argv[1:]))
