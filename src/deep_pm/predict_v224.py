"""Evaluate no target outcomes. Fixed v224 cross-fitted predictions & donor graph."""
from pathlib import Path
import os, sys, gc
import numpy as np
import pandas as pd
import healpy as hp
from scipy.spatial import cKDTree
from .roles_v224 import db224,xyz
from .io import read_summary,digest,save_json
from .accept_quality_v223 import clean

def sky(f):
    return xyz(f.ra_deg.to_numpy(),f.dec_deg.to_numpy())

def assign(f):
    p=hp.ang2pix(32,f.ra_deg.to_numpy(),f.dec_deg.to_numpy(),lonlat=True)
    f['pix']=p
    f['fold']=(((hp.pix2ang(32,p,lonlat=True)[0]+36)%360)//72).astype(int)
    f['family']=f.cam.fillna('?').str.split('|',regex=False).str[0]
    f['cstar']=f.pointlike.fillna(False)
    f['mag']=np.floor(f.r*2).fillna(-10).astype(int)
    f['colour']=np.isfinite(f.obs_gi)
    return f

def far(f,k):
    # distance from *entire* 72-degree longitude sector, including pixel centre assignment
    d=np.abs((f.ra_deg.to_numpy()-72*k+180)%360-180)
    a=np.maximum(d-36,0)
    return (f.fold.to_numpy()!=k)&(np.cos(np.deg2rad(f.dec_deg))*np.sin(np.deg2rad(np.minimum(a,90)))>np.sin(np.deg2rad(1)+hp.max_pixrad(32)))

def regress(f):
    x=np.column_stack([np.ones(len(f)),f.r-21])
    y=f[['pm_e','pm_n']].to_numpy()
    a=np.zeros((2,2))
    p=hp.ang2pix(8,f.ra_deg.to_numpy(),f.dec_deg.to_numpy(),lonlat=True)
    ids,idx=np.unique(p,return_inverse=True)
    for i in range(12):
        w=1/np.maximum(1,np.linalg.norm(y-x@a,axis=1)/8)
        h=x.T*w
        a=np.linalg.solve(h@x,h@y)
    # Delete spatial groups at the converged robust weights. Fit conditional on groups.
    def by(v):
        return np.stack([np.bincount(idx,weights=z) for z in v.T],axis=1)
    g=by(np.column_stack([w,w*x[:,1],w*x[:,1],w*x[:,1]**2])).reshape(-1,2,2)
    b=by((x[:,:,None]*(w[:,None]*y)[:,None,:]).reshape(-1,4)).reshape(-1,2,2)
    jack=np.linalg.solve((h@x)-g,h@y-b)
    cov=np.cov(jack.reshape(len(g),4).T)*(len(g)-1)**2/len(g)
    # Add deterministic train-block subset check using actual robust refits elsewhere.
    return a,cov,np.median(y,axis=0)

KEY=['family','cstar','mag','colour']
def ranges(f):
    z=f.groupby(KEY,observed=True).obs_gi.agg(['size','min','max'])
    return z[z['size']>=30]

def supported(f,z):
    a=z.reindex(pd.MultiIndex.from_frame(f[KEY]))
    col=f.obs_gi.to_numpy()
    return (a['size'].notna().to_numpy()&(~np.isfinite(col)|(
        (col>=a['min'].to_numpy())&(col<=a['max'].to_numpy()))))

def low(f,model):
    ok=supported(f,model['domain'])
    x=np.column_stack([np.ones(len(f)),f.r.fillna(21)-21])*ok[:,None]
    pm=x@model['coef']
    H=np.kron(x,np.eye(2)).reshape(-1,2,4)
    V=(H@model['cov'])@H.swapaxes(1,2)
    return ok,pm,np.column_stack([V[:,0,0],V[:,1,1],V[:,0,1]])

def donors(f,model,permute=False):
    keep,u,_=low(f,model)
    z=f.loc[keep].sort_values('physical_id').copy()
    u=low(z,model)[1]
    y=z[['pm_e','pm_n']].to_numpy()-u
    y/=np.maximum(1,np.linalg.norm(y,axis=1)[:,None]/15)
    take=np.arange(len(z))
    if permute:
        density=z.groupby('pix').pix.transform('size').to_numpy()
        for j in z.groupby(['family',np.minimum(3,z.sdss_runs),np.floor(np.log2(density))],observed=True).indices.values():
            jj=j[np.argsort(z.pix.to_numpy()[j],kind='stable')]
            take[jj]=np.roll(jj,len(jj)//2)
    diff=(z.pix.to_numpy()!=z.pix.to_numpy()[take])
    perm=y[take].copy()
    perm[~diff]=0
    return dict(tree=cKDTree(sky(z)),y=y,perm=perm,ok=diff,
       V=z[['ve','vn','cen']].to_numpy(),run=z.run.fillna('').to_numpy(),
       night=z.night.fillna('').to_numpy(), ids=z.physical_id.to_numpy(),
       origin=z.origin.to_numpy(),lev=z.maximum_group_leverage.to_numpy(),
       r=z.r.to_numpy(),density=len(z))

def local(f,t,ok,record=False):
    n=len(f)
    ds,ii=t['tree'].query(sky(f),k=24,distance_upper_bound=2*np.sin(np.deg2rad(.25)))
    m=ii<t['density']
    j=np.where(m,ii,0)
    assert t['density'] and not np.any((t['ids'][j]==f.physical_id.to_numpy()[:,None])&m)
    early=(t['run'][j]==f.run.fillna('!').to_numpy()[:,None])&m
    late=(t['night'][j]==f.night.fillna('!').to_numpy()[:,None])&m
    v=t['V'][j]
    w=(1+.5*(early|late))*m/np.clip((v[:,:,0]+v[:,:,1])/2,4.,100.)
    w/=np.maximum(w.sum(1,keepdims=True),1.e-15)
    neff=1/np.maximum((w*w).sum(1),1.e-15)
    neff[~m.any(1)]=0
    use=(neff>=5-1.e-9)&ok
    noise=np.einsum('ij,ijk->ik',w*w,v)
    a=4/(4+noise[:,:2])*use[:,None]
    def predict(y):return a*np.einsum('ij,ijk->ik',w,y[j])
    z=predict(t['y'])
    var=noise*np.column_stack([a**2,a[:,0]*a[:,1]])
    # Influence from deleting a control's representative early or late group.
    y=t['y'][j]
    groups={}
    for name in (('run','night') if record else ()):
        labels=pd.factorize(t[name])[0][j]
        first=np.ones_like(m)
        s2=np.zeros((n,2))
        for k in range(j.shape[1]):
            eq=(labels==labels[:,k,None])&m
            if k:first[:,k]=~eq[:,:k].any(1)
            if not (m[:,k]&first[:,k]).any():continue
            u=w*(~eq)
            u/=np.maximum(1.e-15,u.sum(1,keepdims=True))
            n2=np.einsum('ij,ij->i',u,u)
            shrink=4/(4+np.einsum('ij,ijk->ik',u*u,v[:,:,:2]))
            delta=shrink*np.einsum('ij,ijk->ik',u,y)*(n2<=.2+1e-10)[:,None]-z
            s2+=delta**2*(m[:,k]&first[:,k]&use)[:,None]
        ng=(first&m).sum(1)
        groups[name]=ng
        groups[name+'_drop']=np.sqrt(s2.sum(1)*(ng-1).clip(min=0)/np.maximum(1,ng))
    geom=dict(neff=neff,count=m.sum(1),nearest=np.where(m[:,0],np.rad2deg(ds[:,0]),np.nan),
       distance=(w*np.where(m,np.rad2deg(ds),0)).sum(1),maxw=w.max(1),early=(w*early).sum(1),
       late=(w*late).sum(1),nonshared=(w*~(early|late)).sum(1),permuted=(w*t['ok'][j]).sum(1),
       lev=(w*t['lev'][j]).sum(1),**{'donor_'+k:v for k,v in groups.items()})
    graph=None
    if record:
        row,col=np.where(m&use[:,None])
        graph=pd.DataFrame(dict(target=f.physical_id.to_numpy()[row],control=t['ids'][j[row,col]],
            we=w[row,col]*a[row,0],wn=w[row,col]*a[row,1],sep=np.rad2deg(ds[row,col]),
            early=early[row,col],late=late[row,col]))
    # Linearised transfer of the same low-order fit into donors and target.
    terms=np.column_stack([np.ones(n),f.r.fillna(21)-21])*ok[:,None]
    src=np.column_stack([np.ones(n),np.sum(w*(t['r'][j]-21),1)])
    H=np.kron(terms,np.eye(2)).reshape(-1,2,4)-a[:,:,None]*np.kron(src,np.eye(2)).reshape(-1,2,4)
    return z,var,use,geom,predict(t['perm']),graph,H

def frame_pred(f,model,trees,kind):
    ok,b,var=low(f,model)
    graph=None
    local_pm,lv,use,params,shuffle,graph,H=local(f,trees['control'],ok,kind in ('qso','cluster','gaia'))
    out=pd.DataFrame(dict(physical_id=f.physical_id.to_numpy(),fold=f.fold.to_numpy(),
                   supported=ok,local=use,**params))
    for label,x in [('low',b),('z',b+local_pm),('null',b+shuffle),
            ('const',ok[:,None]*model['const'])]:
        out[label+'_e'],out[label+'_n']=x.T
    V=(H@model['cov'])@H.swapaxes(1,2)
    zv=np.column_stack([V[:,0,0],V[:,1,1],V[:,0,1]])+lv
    for label,x in [('z',zv),('low',var)]:
        out[label+'ve'],out[label+'vn'],out[label+'cen']=x.T
    if kind in ('qso','cluster','gaia'):
        for name in ('galaxy','faint'):
            mz,vz,uz,gz,_,_,_=local(f,trees[name],ok)
            out[name+'_e'],out[name+'_n']=(b+mz).T
            out[name+'_neff']=gz['neff']
            out[name+'_noise']=vz[:,:2].sum(1)
            out[name+'_supported']=uz
        out['noise']=lv[:,:2].sum(1)
        # variance and effective N matched galaxy sensitivity; retain loss
        out['match']=use&out.galaxy_supported&(
          (abs(np.log(out.galaxy_neff.clip(lower=.01)/out.neff.clip(lower=.01)))<=np.log(1.25))|
          (abs(np.log(out.galaxy_noise.clip(lower=.01)/out.noise.clip(lower=.01)))<=np.log(1.25)))
        if model['strict'] is not None:
            out['strict'],z,_=low(f,model['strict'])
            out['strict_e'],out['strict_n']=z.T
        else:out['strict']=False;out['strict_e']=0.;out['strict_n']=0.
    return out,graph

def fit(f):
    a,c,m=regress(f)
    return dict(domain=ranges(f),coef=a,cov=c,const=m)

def model_for(dev,qso,k):
    use=dev.loc[far(dev,k)]
    assert not use.fold.eq(k).any()
    model=fit(use)
    u=use[~use.run.isin(qso.run)]
    v=u[~u.night.isin(qso.night)]
    model['strict']=fit(v) if len(v)>100 and v.pix.nunique()>=8 else None
    return model,dict(train=len(dev),buffered=len(use),drop_scan=len(u),drop_both=len(v),
                      coef=model['coef'],cov=model['cov'],constant=model['const'],
                      domains=len(model['domain']),test=len(qso))

META='i.physical_id,i.ra_deg,i.dec_deg,i.r,i.obs_gi,i.cam,i.pointlike,i.run,i.night,i.origin,i.sdss_runs,i.maximum_group_leverage'
def inputs(d,db):
    w=d.parent/'v2.23'
    signed=read_summary(d/'public/roles.json')
    for key,v in zip(('idx','roster','candidates'),('index','roles','candidates')):
        p=d/f'private_{v}.parquet'
        assert digest(p)==signed['hashes'][('index','roles','candidates').index(v)]
        db.read_parquet(str(p)).create_view(key)
    for key,p in [('cluster',w/'private_cluster_check.parquet'),('gaia',d/'private_gaia.parquet'),('stars',w/'private_external_j.parquet')]:
        db.read_parquet(str(p)).create_view(key)
    # Project PMs exclusively for fitted donors.
    def controls(where):
        a=db.sql(f"""select {META},i.pm_e,i.pm_n,i.ve,i.vn,i.cen
           from idx i inner join roster u using(physical_id) where {where}
           order by i.physical_id""").df()
        assert a.physical_id.is_unique
        return assign(a)
    dev=controls("u.role='dev' and i.spec and i.r>=18 and i.r<23.5")
    pool=controls("u.role='control' and i.r>=21 and i.r<23")
    gal=controls("u.role='galaxy' and i.r>=21 and i.r<22")
    conditions=dict(qso="join roster u using(physical_id) where u.role='test' and i.r>=18 and i.r<23.5",
                    gaia="semi join gaia using(physical_id)",cluster="semi join cluster using(physical_id)",
                    stars="semi join stars using(physical_id) where i.primary_sample and i.status='finite' and i.r>=18 and i.r<23.5")
    targets={k:assign(db.sql(f"select {META} from idx i {s} order by i.physical_id").df())
              for k,s in conditions.items()}
    targets['candidates']=assign(db.sql("""select * from candidates anti join
            (select physical_id from roster where role in ('control','dev','galaxy')) a using(physical_id) order by physical_id""").df())
    donor=set(dev.physical_id)|set(pool.physical_id)|set(gal.physical_id)
    assert len(donor)==len(dev)+len(pool)+len(gal)
    assert all(len(f) and f.physical_id.is_unique and not donor.intersection(f.physical_id) for f in targets.values())
    assert len(targets['cluster'])==1609 and len(targets['gaia'])==1612
    print('targets',len(dev),len(pool),len(gal),{k:len(v) for k,v in targets.items()},flush=True)
    return dev,pool,gal,targets

def prepare(dev,pool,gal,targets,k):
    target=targets['qso']
    model,stats=model_for(dev,target[target.fold.eq(k)],k)
    def window(f,r):return f[f.r.ge(r)&f.r.lt(r+1)&f.fold.eq(k)]
    trees={'control':donors(window(pool,21),model,True),'faint':donors(window(pool,22),model),
           'galaxy':donors(window(gal,21),model)}
    stats['controls']={n:t['density'] for n,t in trees.items()}
    return model,trees,stats

def score_block(f,m,trees,kind):
    pieces=[];graphs=[]
    for i in range(0,len(f),24000):
        z,g=frame_pred(f.iloc[i:i+24000],m,trees,kind)
        pieces.append(z)
        if g is not None:graphs.append(g)
    return pd.concat(pieces,ignore_index=True),pd.concat(graphs,ignore_index=True) if graphs else None

def seal(z,p):
    assert z.physical_id.is_unique and np.isfinite(z[['z_e','z_n','zve','zvn','zcen']]).all().all()
    if p.exists():pd.testing.assert_frame_equal(z,pd.read_parquet(p),check_exact=True)
    else:
        tmp=p.with_suffix('.draft')
        z.to_parquet(tmp,index=False,compression='zstd')
        tmp.replace(p)
    return digest(p)

def main(d,replay=False):
    receipt=d/'public/predict.json'
    stamp=dict(source=digest(Path(__file__)),roles=digest(d/'public/roles.json'),protocol=digest(Path('results/summary/v224_plan.json')))
    if receipt.exists():
        assert read_summary(receipt)['inputs']==stamp
        if not replay:return
    with db224() as db:
        dev,pool,gal,targets=inputs(d,db)
    details=[];subset={k:[] for k in targets};checks={}
    for k in ([2] if replay else range(5)):
        m,trees,stat=prepare(dev,pool,gal,targets,k)
        for key,f in targets.items():
            f=f.loc[f.fold.eq(k)]
            if not len(f):continue
            z,graph=score_block(f,m,trees,key)
            if replay:
                old=pd.read_parquet(d/f'private_{key}_predictions.parquet',filters=[('fold','=',k)])
                pd.testing.assert_frame_equal(old.reset_index(drop=True),z,check_exact=True)
                checks[key]=len(z)
            elif graph is not None:
                gpath=d/f'private_edges_{key}_{k}.parquet'
                graph.to_parquet(gpath,index=False,compression='zstd')
                stat['graph_'+key]=[len(graph),digest(gpath)]
            subset[key].append(z)
            print('predicted',k,key,len(z),z.supported.sum(),z.local.sum(),flush=True)
        details.append(stat)
        del trees;gc.collect()
    if replay:return checks
    out={}
    for key,parts in subset.items():
        z=pd.concat(parts,ignore_index=True)
        assert len(z)==len(targets[key])
        out[key]=dict(n=len(z),supported=z.supported.sum(),local=z.local.sum(),sha=seal(z,d/f'private_{key}_predictions.parquet'))
    save_json(receipt,clean(dict(inputs=stamp,fit=details,products=out)))
if __name__=='__main__':
    assert __debug__ and os.environ.get('SLURM_JOB_ID')
    main(Path(os.environ['PSCRATCH'])/'deep-proper-motion/v2.24')
