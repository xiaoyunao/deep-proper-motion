"""Read-only physical dependence audit of sealed v224 statistics, no new calibration."""
import os
from pathlib import Path
import numpy as np
import pandas as pd
import healpy as hp
from .catalogue_v223 import Catalogue
from .accept_quality_v223 import clean
from .io import save_json,read_summary,digest
from .evaluate_v224 import methods
from .predict_v224 import fit,far,assign,low

def links(c,d):
    db=c.db
    receipt=read_summary(d/'public/predict.json')
    # Cover multiple sky folds without retrieving actual visit files for the whole sky.
    files=[d/f'private_edges_qso_{k}.parquet' for k in range(5)]
    for f,r in zip(files,receipt['fit']):assert digest(f)==r['graph_qso'][1]
    db.read_parquet([str(f) for f in files]).create_view('edges')
    db.read_parquet(str(d/'private_roles.parquet')).create_view('rr')
    db.read_parquet(str(d/'private_index.parquet')).create_view('ii')
    db.read_parquet(str(d/'private_qso_predictions.parquet')).create_view('pred')
    a=db.sql("""select count(*),count(distinct target),count(distinct control),
        count_if(t.role is distinct from 'test' or s.role is distinct from 'control'
              or t.fold<>s.fold or target=control or sep>0.50001)
        from edges left join rr t on target=t.physical_id left join rr s on control=s.physical_id""").fetchone()
    assert not a[3] and a[1]==receipt['products']['qso']['local']
    b=db.sql("""select quantile_cont(n,[.16,.5,.84,1]),quantile_cont(w,[.16,.5,.84,1]) from
       (select control,count(*) n,sum(we) w from edges group by 1)""").fetchone()
    detail=db.sql("""with u as (
      select fold,origin, count(*) n from pred p join ii i using(physical_id)
      where local and r>=21 and r<23 and key_id>=0 group by all having n>=10),
      blocks as (select * from u qualify row_number() over (partition by fold order by hash(origin,224),origin)<=8)
      select i.physical_id,i.origin,i.status,i.component,i.key_id from ii i
       semi join blocks using(origin) where i.spec and i.primary_sample and i.key_id>=0
       and i.r>=21 and i.r<23 order by i.physical_id""").df()
    print('role and edge closure',a,len(detail),flush=True)
    v=c.details(detail)
    assert (v.fit_ids.str.len()>0).all()
    ids=v.ids.explode()
    assert ids.is_unique
    db.register('di',detail)
    e=db.sql("""select target,control,sep,early,late,we,wn from edges
       semi join di t on target=t.physical_id semi join di s on control=s.physical_id""").df()
    assert not e.duplicated(['target','control']).any()
    db.register('ed',e)
    g=v.set_index('physical_id').groups.map(set).to_dict()
    x=np.array([[sum(s.startswith('SDSS:') for s in u),sum(not s.startswith('SDSS:') for s in u)]
                for u in (g[p]&g[q] for p,q in zip(e.target,e.control))])
    e['E']=x[:,0];e['L']=x[:,1]
    rows=[]
    for k,t in e.groupby(pd.cut(e.sep,[0,.10,.21,.5]),observed=True):
        rows.append([str(k),len(t),t.target.nunique(),t.control.nunique(),
            (t.E>0).mean(),(t.L>0).mean(),((t.E+t.L)==0).mean(),t.early.mean(),t.late.mean(),
            t.E.mean(),t.L.mean()])
    # The full donor neighbourhood is only observable here for an interior subset.
    graph=db.sql("""select i.physical_id,p."count" as n from ii i join pred p using(physical_id)
                      semi join di using(physical_id) where p.local""").df()
    sizes=[]
    for target,s in e.groupby('target'):
        u=set.union(*[g[z] for z in s.control])
        sizes.append([target,len(s),sum(k.startswith('SDSS:') for k in u),sum(not k.startswith('SDSS:') for k in u)])
    j=pd.DataFrame(sizes,columns=['physical_id','size','sd','ns']).merge(graph)
    complete=j[j['size']==j.n]
    out=dict(edges=a,reuse=b,origins=v.origin.nunique(),sources=len(detail),members=len(ids),pairs=len(e),
        actual_groups=rows,complete=len(complete),groups=complete[['sd','ns']].quantile([.16,.5,.84]).to_numpy())
    print('physical',out,flush=True)
    return out

def resample(c):
    db=c.db
    dev=assign(db.sql("""select i.r,i.pm_e,i.pm_n,i.ra_deg,i.dec_deg,i.cam,i.pointlike,i.obs_gi
      from ii i join rr a using(physical_id) where i.spec and a.role='dev' and i.r>=18 and i.r<23.5
      order by i.physical_id""").df())
    k=2
    train=dev.loc[far(dev,k)].copy()
    valid=dev.loc[dev.fold.eq(k)]
    m=fit(train)
    keep,base,v=low(valid,m)
    parts=hp.ang2pix(8,train.ra_deg.to_numpy(),train.dec_deg.to_numpy(),lonlat=True)%12
    errs=[]
    for j in range(12):
        b=fit(train.loc[parts!=j])
        yes,u,_=low(valid,b)
        errs.append(u-base)
    a=np.array(errs)
    return dict(groups=12,n=int(keep.sum()),actual_rms=np.sqrt(np.mean(a[:,keep,:]**2,axis=(0,1))*11),
               conditional=np.sqrt(v[keep,:2].mean(0)))

def field_noise(c):
    db=c.db
    # Mean correction error from donor reuse vs diagonal-only, independent donor pieces only.
    # Not added to the empirical scatter.
    df=db.sql("""select i.physical_id,i.ra_deg,i.dec_deg,i.draw,p.local
          from ii i join pred p using(physical_id) where i.r>=21 and i.r<23""").df()
    pix=hp.ang2pix(128,df.ra_deg.to_numpy(),df.dec_deg.to_numpy(),lonlat=True)
    v=hp.ang2vec(df.ra_deg.to_numpy(),df.dec_deg.to_numpy(),lonlat=True)
    s=df[(np.array(hp.pix2vec(128,pix)).T*v).sum(1)>=np.cos(np.deg2rad(.21))].copy()
    s['field']=pix[s.index]
    s=s.sort_values('draw')
    s['rankid']=s.groupby('field').cumcount()
    db.register('caps',s)
    rows=[]
    for n in (5,10,20,40):
        stats=db.sql(f"""with a as (select * from caps where rankid<{n} and field in
        (select field from caps where rankid={n-1})),
        raw as (select field,control,sum(we)^2 as e,sum(wn)^2 as n,sum(we^2) de,sum(wn^2) dn
            from a join edges on target=physical_id group by 1,2),
        f as (select field,sum(e*ind_e+n*ind_n)/{n*n} joint,
             sum(de*ind_e+dn*ind_n)/{n*n} diagonal from raw join ii on control=physical_id group by 1)
        select count(*),count(joint),sqrt(sum(joint)/count(*)),sqrt(sum(diagonal)/count(*)) from
           (select distinct field from a) left join f using(field)""").fetchone()
        rows.append([n,*stats])
    return rows

def main(d):
    with Catalogue(d.parent/'v2.23/release.json') as c:
        a=links(c,d)
        z=field_noise(c)
        s=resample(c)
    save_json(d/'public/dependence.json',clean(dict(links=a,noise=z,refit=s,
       source=digest(Path(__file__)),predictions=digest(d/'public/predict.json'))))
if __name__=='__main__':
    assert __debug__ and os.environ.get('SLURM_JOB_ID')
    main(Path(os.environ['PSCRATCH'])/'deep-proper-motion/v2.24')
