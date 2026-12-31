"""NGC 5466. Frozen positions and memberships. Remove one visit group, refit W0 once.
The 4/9/11 common supports were counted before choosing largest by coverage only.
"""
import sys
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pyarrow.compute as pc
from deep_pm.catalogue_v227 import transport
from deep_pm.coordinate_metric import forward_jacobian,native_covariance,fit_vector_motion
from deep_pm.astrometry import years
from deep_pm.standard_motion import icrs_motion
from deep_pm.stereographic import from_record
from clusters_freeze import g,ROOT,PUB
from v228_stars_check import tangent

def sparse(path,k,ids,columns):
    sieve=pa.array(list(ids))
    hits=[]
    for part in pq.ParquetFile(path).iter_batches(columns=columns,batch_size=65536,use_threads=False):
        z=part.filter(pc.is_in(part.column(part.schema.get_field_index(k)),value_set=sieve))
        if z.num_rows:hits.append(z.to_pandas(use_threads=False))
    return pd.concat(hits,ignore_index=True)

def inp():
    base=g.PS/'v2.26'
    assert g.sha(base/'solution.json')=='cca228c0408d53e097485d593c2ee6d818885c34006c223dc2dd29083f0a0c24'
    info=g.read(base/'solution.json')
    def obj(key):
        file=info['files']['history'][key]
        assert g.sha(base/file)==info['sha'][file]
        return base/file
    t=g.load('private_historical_ngc.parquet',columns='physical_id on faint stratum E N ra dec member_sha'.split())
    assert t.physical_id.is_unique and len(t)==1606
    signed=ROOT/'ngc_visits.parquet'
    assert g.read(signed.with_suffix('.json'))['hash']==g.sha(signed)
    q=pd.read_parquet(signed)
    v=q[q.physical_id.isin(t.physical_id)].copy()
    assert v.detection_id.is_unique and len(v)==14461
    a=sparse(obj('panel'),'physical_id',t.physical_id,
             'physical_id detection_id component jx jy ra_deg dec_deg observation_time sigma_east_mas sigma_north_mas'.split())
    inf=sparse(obj('influence'),'detection_id',v.detection_id,['detection_id','e','n'])
    err=sparse(obj('held'),'physical_id',t.physical_id,['physical_id','side','unit','group','kind','de','dn'])
    u=v.merge(a,on=['physical_id','detection_id'],validate='one_to_one').merge(inf,on='detection_id',validate='one_to_one')
    assert len(v)==len(u)==len(inf)==len(a) and np.array_equal(v.detection_id,u.detection_id)
    anchor=g.read(g.PS/'v2.7/main-production/adopted_reference.json')
    assert u.component.nunique()==1
    part=anchor['components'][int(u.component.iloc[0])]
    orig=g.PS/part['folder']/'private_c0_unfiltered.npz'
    assert g.sha(orig)==part['graph']
    with np.load(orig,allow_pickle=False) as f:center=from_record(f)
    return t,u,err,center

def estimate(data,sel,center):
    pos,year,cov=data
    model=fit_vector_motion(pos[sel],year[sel],cov[sel],2015.5)
    st=icrs_motion(*model.coeff,center)
    return st['pm_icrs_masyr'],st['position_deg']

def run():
    t,v,res,center=inp()
    print('signed NGC 5466 exposure replay',len(t),len(v),len(res),flush=True)
    early=v.survey.eq('SDSS').to_numpy(dtype=bool)
    v['scan']=v.group.str.rsplit(':',n=1).str[0]
    jac=forward_jacobian(v.ra_deg,v.dec_deg,center)
    cov=jac@native_covariance(v[['sigma_east_mas','sigma_north_mas']],50.)@jac.transpose(0,2,1)
    xy=v[['jx','jy']].to_numpy()-np.einsum('nab,nb->na',jac,v[['e','n']].to_numpy(float))
    data=xy,years(v.observation_time),cov
    groups=v.groupby('physical_id').indices
    ordered=[groups[k] for k in t.physical_id]
    arr=np.array([estimate(data,i,center)[0] for i in ordered])
    original=t[['E','N']].to_numpy(float)
    worst=abs(original-arr).max()
    print('parity mas/yr',worst,flush=True)
    assert worst<1e-5
    before=np.einsum('nij,nj->ni',transport(t.ra,t.dec,g.CENTER),original)
    full=g.balance(t,g.CENTER,[t.stratum])
    np.testing.assert_allclose((full@before)[:,0],[-6.3532624339,-6.2863296767],atol=1e-7)
    panel=pd.read_csv(PUB/'ngc_visits.csv')
    results=[]
    hold=[]
    for name,col,where in [('scan','scan',early),('night','night',~early),('exposure','exposure_id',~early)]:
        info=panel[(panel.axis==name)&panel.shared_all.eq(1)].copy()
        info['total']=info.on_bright+info.on_faint
        peak=info.sort_values(['total','rank'],ascending=[False,True]).iloc[0]
        chosen=sorted(v.loc[where,col].unique(),key=str)[int(peak['rank'])]
        remove=where&v[col].eq(chosen).fillna(False).to_numpy(dtype=bool)
        ids=set(v.loc[remove,'physical_id'])
        touch=t.physical_id.isin(ids).to_numpy(dtype=bool)
        assert int(np.sum(touch&t.on))==peak.total
        valid=np.ones(len(t),bool)
        after=before.copy()
        for row in np.flatnonzero(touch):
            idx=np.asarray(ordered[row],dtype=np.int64)
            sel=idx[~remove[idx]]
            if (np.unique(data[1][sel]).size<3 or not early[sel].any() or early[sel].all()):
                valid[row]=False
                continue
            mu,coord=estimate(data,sel,center)
            alt=transport([coord[0]],[coord[1]],g.CENTER)[0]@mu
            np.testing.assert_allclose(alt,tangent([coord[0]],[coord[1]],g.CENTER)[0]@mu,atol=1e-8)
            after[row]=alt
        modes=[('delete_members',~touch),('refit_retained',valid),('refit_exposed',valid&touch)]
        for label,test in modes:
            sub=t.loc[test].reset_index(drop=True)
            w=g.balance(sub,g.CENTER,[sub.stratum])
            row=dict(axis=name,rank=int(peak['rank']),test=label,n_exposed=int(peak.total),
                     baseline_target=int(t.on.sum()),visits_removed=remove.sum(),
                     eligible_bright=(sub.on&~sub.faint).sum(),eligible_faint=(sub.on&sub.faint).sum(),
                     lost_after_removal=(~valid&t.on).sum())
            if w is not None:
                A=w@before[test];B=w@after[test]
                # Independent sum by retained geometry, including repeated first scans.
                partial=[];mass=0
                for k in range(8):
                    l=(sub.stratum.eq(k)&sub.on).to_numpy(dtype=bool)
                    ib=l&~sub.faint.to_numpy(dtype=bool);jf=l&sub.faint.to_numpy(dtype=bool)
                    n=min(ib.sum(),jf.sum())
                    if n:
                        mass+=n
                        partial.append(n*np.array([after[test][ib].mean(0),after[test][jf].mean(0)]))
                np.testing.assert_allclose(np.sum(partial,axis=0)/mass,B,atol=1.e-9)
                row['overlap_strata']=len(partial)
                for j,tag in enumerate(('bright','faint','difference')):
                    r=w[j] if j<2 else w[1]-w[0]
                    row[tag+'_effective']=1/(r@r)
                    row[tag+'_n']=np.count_nonzero(r)
                    for prefix,mu in [('before',A),('after',B),('change',B-A)]:
                        row.update(g.v2(prefix+'_'+tag,mu[j] if j<2 else mu[1]-mu[0]))
            results.append(row)
        if name=='exposure':continue
        # Archived v226 held residuals use an entire scan/night, not a single exposure.
        z=res.loc[res.side.eq(int(name=='night'))&res['group'].isin(v.loc[remove,'group'])]
        z=z.groupby('physical_id')[['de','dn']].mean().join(t.set_index('physical_id')[['on','faint']])
        for (on,faint),s in z.groupby(['on','faint']):
            r=dict(axis=name,rank=int(peak['rank']),on=on,faint=faint,n=len(s))
            if len(s)>=5:
                y=s[['de','dn']].values
                r.update(g.v2('mean',y.mean(0)));r.update(g.v2('median',np.median(y,axis=0)))
                r.update(g.mat('empirical',np.cov(y.T)))
            hold.append(r)
    assert len(results)==9 and hold
    print('NGC primary group deletion',len(results),len(hold),flush=True)
    g.PUBLIC=PUB
    g.emit('ngc_leave',results)
    g.emit('ngc_position',hold)
    g.save(PUB/'ngc_replay.json',dict(baseline=g.PIN,script=g.sha(__file__),visits=len(v),targets=int(t.on.sum()),
        parity=float(worst),n=len(t),scope='Old selection only. Largest shared group in each class by target coverage, then rank. No threshold changed.'))
if __name__=='__main__':run()
