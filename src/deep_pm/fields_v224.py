"""Same-field averaging, signed covariance, external tests. No modification of J."""
import os
from pathlib import Path
import numpy as np
import pandas as pd
import healpy as hp
from .evaluate_v224 import read,summary,methods,groups,interval,mask_stats
from .io import digest,read_summary,save_json
from .accept_quality_v223 import clean
from .roles_v224 import db224,xyz

SCALES=((.10,256),(.21,128),(.50,32),(1.,16),(2.,8))
def moments(y,block,root=False):
    a=np.atleast_2d(y).reshape(len(y),-1)
    g=pd.factorize(block)[0];n=np.bincount(g)
    fun=(lambda x:np.sqrt(np.maximum(0,x))) if root else (lambda x:x)
    point=fun(a.mean(0))
    out=dict(point=point,n=len(a))
    if len(n)>2:
        stats=np.column_stack([np.bincount(g,weights=v) for v in a.T])
        r=interval(point,fun((a.sum(0)-stats)/(len(a)-n[:,None])),n)
        out.update({k:r[k] for k in ['valid','lo','hi','neff']})
    return out

def rms(y,b):
    return moments(np.column_stack([y*y,(y*y).sum(1)]),b,True)

def pairs(x,f,sub,vec,b):
    # unordered field pairs. Both cross axes kept; adjacent stable draws, no overlapping pairs
    a=sub[:,0:sub.shape[1]-1:2].ravel();c=sub[:,1::2].ravel()
    sep=np.rad2deg(np.arccos(np.clip((vec[a]*vec[c]).sum(1),-1,1)))
    blocks=np.repeat(b,sub.shape[1]//2)
    early=f.run.to_numpy();late=f.night.to_numpy();dominant=f.dominant_group.to_numpy()
    u=early[a]==early[c];v=late[a]==late[c]
    used=np.unique(sub);center=x[used].mean(0)
    def products(y):
        return (y[a,:,None]*y[c,None,:]).reshape(-1,4)
    p=np.column_stack([products(x),products(x-center)])
    out=[]
    for l,h in zip([0,.10,.21,.5,1,2],[.10,.21,.5,1,2,4.01]):
        for k,filt in enumerate([np.ones_like(u),u,v,~u&~v,dominant[a]==dominant[c]]):
            take=(sep>=l)&(sep<h)&filt
            if take.sum()>=5:
                out.append([l,h,k,moments(p[take],blocks[take])])
    return out

def caps(f,tag):
    vec=xyz(f.ra_deg,f.dec_deg)
    f=f.reset_index(drop=True)
    pm=dict(J=f[['pm_e','pm_n']].to_numpy())
    if 'z_e' in f:pm=methods(f,False)
    ind=f[['ind_e','ind_n']].to_numpy()
    total=f[['ve','vn']].to_numpy()
    out=[]
    for deg,ns in SCALES:
        pix=hp.ang2pix(ns,f.ra_deg.to_numpy(),f.dec_deg.to_numpy(),lonlat=True)
        keep=np.flatnonzero((vec*np.array(hp.pix2vec(ns,pix)).T).sum(1)>=np.cos(np.radians(deg)))
        order=keep[np.lexsort((f.draw.to_numpy()[keep],pix[keep]))]
        cell,start,count=np.unique(pix[order],return_index=True,return_counts=True)
        for minimum in (5,10,20,40):
            k=count>=minimum
            cells=cell[k]
            snap=dict(radius=deg,minimum=minimum,n=len(cells),eligible=count[k].sum(),sample={})
            out.append(snap)
            if len(cells)<5:continue
            b=hp.ang2pix(8,*hp.pix2ang(ns,cells,lonlat=True),lonlat=True)
            for n in (5,10,20,40):
                if n>minimum:continue
                sub=order[start[k,None]+np.arange(n)]
                vi=ind[sub].sum(1)/n**2;vn=total[sub].sum(1)/n**2
                row=dict(ind=np.sqrt(vi.mean(0)),naive=np.sqrt(vn.mean(0)))
                for name,x in pm.items():
                    v=x[sub];y=v.mean(1)
                    p=v[:,:n//2].mean(1);q=v[:,n//2:].mean(1)
                    split=(p-q)*np.sqrt((n//2)*(n-n//2))/n
                    raw=p[:,:,None]*q[:,None,:]
                    corr=(p-y.mean(0))[:,:,None]*(q-y.mean(0))[:,None,:]
                    row[name]=dict(mean=moments(y,b),rms=rms(y,b),centered=y.std(0),half=rms(split,b),
                        product=moments(raw,b),centered_product=moments(corr,b),
                        variance_above_ind=moments(y*y-vi,b),
                        coverage_ind=moments((abs(y)<=np.sqrt(vi)).astype(float),b),
                        coverage_diagonal=moments((abs(y)<=np.sqrt(vn)).astype(float),b))
                    if name=='J' and n==minimum and tag=='historical':
                        row['pairs']=pairs(x,f,sub,vec,b)
                        if deg==.21 and n in (10,20):
                            expected={10:(2314,4.062,2.911),20:(371,3.397,1.929)}[n]
                            assert expected[0]==len(cells)
                            np.testing.assert_allclose([row[name][j]['point'][2] for j in ['rms','half']],expected[1:],atol=.00055)
                if 'z' in pm:
                    delta=np.linalg.norm(pm['z'][sub].mean(1),axis=1)**2-np.linalg.norm(pm['J'][sub].mean(1),axis=1)**2
                    row['delta_mse']=moments(delta,b)
                    row['local_share']=f.local.to_numpy()[sub].mean()
                snap['sample'][n]=row
    return out

def inject(g):
    # A rigid east/north pattern and a linear gradient. Static controls are external.
    xy=xyz(g.ra_deg,g.dec_deg)
    changes=np.array([3.7,-1.8])+xy[:,:2]*np.array([1.2,-.8])
    x=g[['pm_e','pm_n']].values
    z=g[['z_e','z_n']].values
    return dict(n=len(g),residual=np.max(abs((x+changes-z)-(x-z)-changes),0))

def pseudo(g,sync):
    # One non-zero bulk velocity per field over same trajectories, actual sampling.
    ix=g.origin.to_numpy()
    n=len(ix)
    change=np.array([-5.,2.])
    y=g[['pm_e','pm_n']].to_numpy()+change
    d=y-g[['z_e','z_n']].to_numpy()-change
    np.testing.assert_allclose(d,methods(g)['z'],atol=1.e-10)
    rows=[]
    for ids in g.groupby('origin').indices.values():
        if len(ids)<5:continue
        s=sync[ids]
        a=s.mean(0)
        cov=np.cov(a.T)
        # Diagonal comparison sums each marginal, thereby losing cross-source terms.
        naive=s.var(1,ddof=1).sum(0)/len(ids)**2
        w=g.iloc[ids]
        rows.append(np.r_[len(ids),w.r.median(),(y[ids]-change).mean(0),d[ids].mean(0),
            cov[0,0],cov[1,1],cov[0,1],naive,w.local.mean()])
    a=np.array(rows)
    return dict(fields=len(a),n=n,mean=a.mean(0),quantiles=np.quantile(a,[.16,.5,.84],0),
       rms=np.sqrt(np.mean(a[:,2:6]**2,0)),velocity=change)

def gaia(d,db):
    read(d,db,'gaia')
    t=pd.read_parquet(d/'private_truth.parquet')
    print('truth columns',list(t),flush=True)
    z=db.sql('select * from pred').df()
    r=pd.read_parquet(d/'private_gaia.parquet')
    a=r[['physical_id','ra_deg','dec_deg','origin','run','night','pointlike','r','obs_gi']].merge(
          t[['physical_id','e','n','ve','vn','cen']],on='physical_id',validate='1:1').merge(z,on='physical_id',validate='1:1')
    a=a.rename(columns={'e':'pm_e','n':'pm_n'})
    s=pd.read_parquet(d/'private_gaia_sync.parquet').set_index('physical_id',verify_integrity=True)
    sync=s.loc[a.physical_id,['d'+str(i) for i in range(96)]].to_numpy().reshape(len(a),48,2)
    assert len(a)==len(z)
    out=dict(total=summary(a,True,True),domain=mask_stats(a),injected=inject(a),pseudo=pseudo(a,sync),
       magnitudes=np.nanquantile(a.r,[0,.16,.5,.84,1]),slices={},motion={})
    for name,f in [('supported',a[a.supported]),('local',a[a.local]),('fallback',a[~a.supported]),
                   ('bright',a[a.r<20]),('fainter',a[a.r>=20])]:
        out['slices'][name]=summary(f,True,True)
    for k,v in a.groupby('fold'):
        out['motion'][str(k)]=summary(v,False,True)
    return out

def external(d,db,label):
    path=d.parent/'v2.11'/('private_'+label+'.parquet')
    assert digest(path)==read_summary(path.parent/'external_inputs.json')[label]
    read(d,db,'stars')
    # Pair on existing, unique ground key. No PM/tail filtering.
    a=db.sql(f"""select i.physical_id,i.ra_deg,i.dec_deg,i.run,i.night,i.r,i.obs_gi,i.high_quality,
      p.supported,p.local,p.low_e,p.low_n,p.z_e,p.z_n,p.zve,p.zvn,p.zcen,p.lowve,p.lowvn,p.lowcen,
      i.pm_e-t.other_e pm_e,i.pm_n-t.other_n pm_n,t.r ext_r,t.source_flag,
      i.ve,t.error_e,i.vn,t.error_n,i.cen,i.sdss_runs
      from read_parquet('{path}') t inner join read_parquet('{d}/private_index.parquet') i
       on i.physical_id=t.ground_id inner join pred p on p.physical_id=i.physical_id
       where t.matched and isfinite(t.other_e+t.other_n) and i.r>=21 and i.r<23
       and i.primary_sample order by i.physical_id""").df()
    assert a.physical_id.is_unique
    ok=(a.error_e>0)&(a.error_n>0)&np.isfinite(a.error_e+a.error_n)
    jvar=a[['ve','vn']].to_numpy().copy()
    ext=a[['error_e','error_n']].to_numpy().copy();ext[~ok]=np.nan
    a[['ve','vn']]=jvar+ext**2
    out={'sha':digest(path)}
    for r in (21,22):
        t=a[(a.r>=r)&(a.r<r+1)]
        same=t[(t.ext_r>=r)&(t.ext_r<r+1)]
        z=dict(all=summary(t,False,True),same=summary(same,False,True),local=summary(t[t.local],False),
               hq=summary(t[t.high_quality],False,True),
               origin={str(k):summary(v,False) for k,v in t.groupby('source_flag',dropna=False)},
               by_scan={str(k):summary(v,False) for k,v in t.groupby(t.sdss_runs.gt(1))},upstream=[])
        valid=t[np.isfinite(t.ve+t.vn)]
        idx=valid.index.to_numpy()
        for rho in (-.5,0,.25,.5):
            V=(jvar[idx]+ext[idx]**2-2*rho*ext[idx]*np.sqrt(jvar[idx]))
            x,y=valid[['pm_e','pm_n']].values.T
            v,w=V.T;c=valid.cen.to_numpy()
            det=v*w-c*c;use=det>0
            chi=(w*x*x-2*c*x*y+v*y*y)[use]/det[use]
            z['upstream'].append([rho,len(chi),np.mean(chi<=-2*np.log(.32)),np.sqrt(np.quantile(chi,.68)/(-2*np.log(.32)))])
        out[str(r)]=z
        print('transfer',label,r,len(t),z['all']['J']['ellipse'],flush=True)
        if label=='HLC' and r==22:
            assert len(t)==47319 and abs(z['all']['J']['ellipse'][0]-.28350)<.00001
    return out

def real_groups(d):
    # Actual exposure intersection in the preserved physical development panel.
    z=pd.read_parquet(d/'private_physical_sources.parquet')
    v=pd.read_parquet(d/'private_physical_visits.parquet')
    s=z[z.role.eq('QSO')&z.r.ge(21)&z.r.lt(23)].reset_index(drop=True)
    out={}
    from scipy.spatial import cKDTree
    if len(s)<10:return {}
    x=xyz(s.ra0,s.dec0)
    a,b=cKDTree(x).query_pairs(2*np.sin(np.deg2rad(1)),output_type='ndarray').T
    sep=np.rad2deg(np.arccos((x[a]*x[b]).sum(1).clip(-1,1)))
    u=s[['e','n']].to_numpy();c=u-u.mean(0)
    block=s.origin.to_numpy()[a]
    for label,g in [('SDSS',v[v.kind.eq('APO/r')]),('NSC',v[~v.kind.eq('APO/r')])]:
        sets=g.groupby('sid').group.agg(set).reindex(s.sid).tolist()
        same=np.array([bool(sets[i]&sets[j]) for i,j in zip(a,b)])
        prod=np.hstack([(q[a,:,None]*q[b,None,:]).reshape(len(a),4) for q in (u,c)])
        out[label]=[]
        for lo,hi in zip([0,.10,.21,.5,1],[.1,.21,.5,1,2]):
            for flag in [True,False]:
                m=(sep>=lo)&(sep<hi)&(same==flag)
                if m.sum()>4:out[label].append([lo,hi,flag,moments(prod[m],block[m])])
    return out

def run(d):
    assert (d/'public/evaluate.json').is_file()
    rec=dict(inputs={'pred':digest(d/'public/predict.json'),'scores':digest(d/'public/evaluate.json'),
                     'truth':digest(d/'private_truth.parquet'),'code':digest(Path(__file__))})
    with db224() as db:
        w=d.parent/'v2.23'
        db.read_parquet(str(d/'private_index.parquet')).create_view('idx')
        select="""i.ra_deg,i.dec_deg,i.pm_e,i.pm_n,i.ve,i.vn,i.ind_e,i.ind_n,i.run,i.night,
             i.dominant_group,i.draw,i.high_quality,i.r"""
        cond="i.primary_sample and i.r>=21 and i.r<23"
        g=db.sql(f"select {select} from idx i where {cond} and i.spec and i.confirmed and not i.trained").df()
        print('caps historical',len(g),flush=True)
        rec['historical']=caps(g,'historical')
        read(d,db,'qso')
        g=db.sql(f"select {select},p.local,p.z_e,p.z_n,p.low_e,p.low_n from idx i join pred p using(physical_id) where {cond}").df()
        print('caps OOF',len(g),flush=True)
        rec['test']=caps(g,'test')
        rec['recommended']=caps(g[g.high_quality],'recommended')
        rec['physical_pairs']=real_groups(d)
        rec['gaia']=gaia(d,db)
        for tag in ('HLC','GPS1+'):rec[tag]=external(d,db,tag)
    save_json(d/'public/fields.json',clean(rec))
    print('FIELDS_OK',flush=True)
if __name__=='__main__':
    assert __debug__ and os.environ.get('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion/v2.24')
