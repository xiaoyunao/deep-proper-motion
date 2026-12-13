"""Mode and footprint are separate. Never require a third match for a pair."""
from pathlib import Path
import os
import healpy as hp
import pandas as pd
import numpy as np
import duckdb
from .closure_scope_v210 import read_scope,locate,BASE
from .io import digest,save_json,read_summary
from .production_science_v27 import science_stats,density,PAIRED_R_EDGES

def sky(f,res,labels=('pm',)):
    # Median uncertainty is a first-order grouped score diagnostic, not an
    # independent-source standard error or a zero-point certificate.
    p=hp.ang2pix(res,f.ra.to_numpy(),f.dec.to_numpy(),lonlat=True)
    group=pd.factorize(f.dominant_group)[0]
    fields=[label+'_'+ax for label in labels for ax in 'en']
    z=f[fields].to_numpy()
    assert np.isfinite(z).all()
    rows=[]
    for h,i in pd.Series(p).groupby(p).indices.items():
        if len(i)<30:continue
        g,u=np.unique(group[i],return_inverse=True)
        if (g>=0).sum()<5:continue
        y=z[i]
        m=np.median(y,0)
        s=1.4826*np.median(abs(y-m),0)
        scores=np.sign(y-m)
        score=np.stack([np.bincount(u,x) for x in scores.T])
        se=1.25331*s*np.sqrt(np.maximum(len(y),(score**2).sum(1)))/len(y)
        if not np.isfinite(se).all():continue
        rows.append([int(h),len(y),int((g>=0).sum()),*m,*s,*se,*np.percentile(np.hypot(y[:,::2],y[:,1::2]),68,axis=0)])
    return dict(nside=res,rows=rows,fields=fields)

def pairs(f):
    rows=[]
    for region,select in [('inside',f.zone==3),('outside',f.zone==1),('edge',~f.zone.isin([1,3])),
                        ('footprint',f.zone.isin([1,3])),('all',np.ones(len(f),bool))]:
        x=f.loc[select].copy()
        x['bin']=pd.cut(x.r,PAIRED_R_EDGES,right=False)
        for mode in ['all','joint',*sorted(x['mode'].unique())]:
            a=x if mode=='all' else x.loc[x['mode'].str.startswith('joint') if mode=='joint' else x['mode'].eq(mode)]
            for mag,u in a.groupby('bin',observed=True):
                entry=dict(region=region,mode=mode,mag=mag.left,n=len(u),ours=science_stats(u.pm_e,u.pm_n))
                for scheme in ['xiao','nsc','three']:
                    cols=[t+'_pm_'+ax for t in (['xiao','nsc'] if scheme=='three' else [scheme]) for ax in 'en']
                    part=u.dropna(subset=cols)
                    entry[scheme]=dict(ours=science_stats(part.pm_e,part.pm_n))
                    for j in range(0,len(cols),2):
                        entry[scheme][cols[j].split('_')[0]]=science_stats(part[cols[j]],part[cols[j+1]])
                rows.append(entry)
    return rows

def stellar(path,mag):
    f=pd.read_parquet(path)
    x=f[f.matched & (f[mag]>=21)&(f[mag]<23.5)].copy()
    out={}
    for ax in 'en':
        y='adopted_'+ax
        d='dm_'+ax
        x['comparison']=x[y]-x[d]
        assert np.isfinite(x[y]+x[d]).all()
        w=x[[y,'comparison']].abs().max(axis=1)
        bins=np.arange(-120,121)
        out[ax]=dict(paired=density(x,y,'comparison',bins,bins),
              residual=density(x,y,d,bins,bins),outside45=sum(w>45),outside120=sum(w>120),
              difference=np.percentile(x[d],[.5,16,50,84,99.5]))
    return out

def run(b):
    w=b/'v2.10'
    root=b/'v2.9'
    assert digest(root/'release.json')==BASE
    arch=root/'adopted/v2.8/adoption/science'
    geom=read_scope(b)
    path=arch/'private_spectra.parquet'
    f=pd.read_parquet(path)
    print('QSO',len(f),f.valid.value_counts(),f['mode'].value_counts(),flush=True)
    f=f.loc[f.valid & np.isfinite(f.pm_e+f.pm_n)].copy()
    assert not f.external.duplicated().any()
    f['zone']=locate(f.ra.to_numpy(),f.dec.to_numpy(),*geom)
    evidence={k:digest(arch/('private_'+k+'.parquet')) for k in ['HLC','GPS1+','spectra']}
    save_json(w/'pairs.json',dict(release=BASE,sha=evidence,rows=pairs(f)))
    save_json(w/'stars.json',{k:stellar(arch/('private_'+k+'.parquet'),mag) for k,mag in [('HLC','r'),('GPS1+','rmag')]})
    main=f.loc[(f.zone==3)&f['mode'].str.startswith('joint') & (f.r>=21)&(f.r<23.5)]
    z={}
    for name,sel in [('joint',main),('xiao',main.dropna(subset=['xiao_pm_e','xiao_pm_n'])),
               ('nsc',f.loc[f.zone.isin([1,3]) & (f.r>=21)&(f.r<23.5)].dropna(subset=['nsc_pm_e','nsc_pm_n']))]:
        z[name]=[sky(sel,n,['pm'] if name=='joint' else ['pm',name+'_pm']) for n in [64,128]]
        print('cells',name,len(sel),[len(t['rows']) for t in z[name]],flush=True)
    save_json(w/'qmaps.json',z)

def held(b):
    w=b/'v2.10'
    folder=w/'scope'
    note=read_summary(folder/'scope.json')
    files=[str(folder/p) for p,h in note['parts'].items() if digest(folder/p)==h]
    assert len(files)==33
    with duckdb.connect() as db:
        db.execute("SET threads=40")
        db.read_parquet(files).create_view('z')
        f=db.sql("""SELECT held.ra as ra,held."dec" as "dec",held.e AS pm_e,held.n AS pm_n,held.grp as dominant_group
              FROM z WHERE zone=3 AND starts_with(mode,'joint') AND held IS NOT NULL""").fetchdf()
        print('held',len(f),flush=True)
        save_json(w/'gmaps.json',dict(n=len(f),cells=[sky(f,n) for n in [64,128]]))
        spec=b/'v2.9/adopted/v2.8/adoption/science/private_spectra.parquet'
        db.read_parquet(str(spec)).create_view('qso')
        rows=db.sql("""SELECT zone,z.mode,count(*) AS n,sum(z.has_sdss_type::int) early_type,
         sum((z.phot_only_r_count>0)::int) phot_only,sum(z.has_neighbour_competition::int) crowded,
         sum((z.sdss_runs>0)::int) early FROM z JOIN qso q ON z.physical_id=q.external WHERE
         q.valid AND q.r>=23 AND q.r<23.5 AND q.xiao_pm_e IS NOT NULL AND q.xiao_pm_n IS NOT NULL
         AND q.nsc_pm_e IS NOT NULL AND q.nsc_pm_n IS NOT NULL GROUP BY ALL""").fetchdf()
        save_json(w/'lineage.json',dict(scope=digest(folder/'scope.json'),rows=rows.to_dict('records')))

if __name__=='__main__':
    import sys
    assert os.getenv('SLURM_JOB_ID')
    (held if 'held' in sys.argv else run)(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
