"""Independent astrometric checks and aggregate-only group export on a compute node.

Read stored private stars, raw V3 sample rows and group actors. Rebuild the
conditional T centre covariance using a Rodrigues rotation and a sum over
individual draws. No dependence on the production group() helper.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import numpy as np
import pandas as pd

UNIT='mas/yr'
PIN='2ff18ee3bab1cd3da56ba26ff2d546a1869c5ac5bed87e5dc3c867b1ca1ecffa'


def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(4<<20),b''):
            h.update(block)
    return h.hexdigest()


def check(mask,why):
    if not mask:
        raise ValueError(why)


def axes(a,d):
    a,d=np.deg2rad([np.atleast_1d(a),np.atleast_1d(d)])
    u=np.c_[np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)]
    e=np.c_[-np.sin(a),np.cos(a),np.zeros(len(a))]
    return u,np.stack([e,np.cross(u,e)],1)


def tangent(a,d,center):
    u,fn=axes(a,d)
    c,fc=axes(*center)
    k=np.cross(u,c)[:,None,:]
    first=np.cross(k,fn)
    rot=fn+first+np.cross(k,first)/(1+(u@c.T)[:,None,:])
    return fc@rot.transpose(0,2,1)


def conditional(g,w,center):
    shift=np.zeros((2,2))
    independent=np.zeros_like(shift)
    mean=np.zeros(2)
    for ix in g.groupby('component',sort=True).indices.values():
        p=g.iloc[ix]
        s=w[ix]
        rot=tangent(p.ra,p.dec,center)
        pm=p[['E','N']].to_numpy(dtype=float)
        mean+=np.einsum('n,nij,nj->i',s,rot,pm)
        cov=np.array(list(p['cov']),dtype=float).reshape(-1,4,4)[:,1::2,1::2]
        draw=np.array(list(p['response']),dtype=float).reshape(-1,48,4)[:,:,1::2]
        draw=draw@rot.transpose(0,2,1)
        stacked=np.array([s@draw[:,k] for k in range(48)])
        shift+=np.cov(stacked,rowvar=False)
        independent+=(s[:,None,None]**2*(rot@cov@rot.transpose(0,2,1)-np.array([
                       np.cov(syn,rowvar=False) for syn in draw]))).sum(0)
    return mean,independent,shift


def xcheck(f,paths):
    from astropy.io import fits
    from astropy.coordinates import angular_separation
    from astropy.time import Time
    # Hash ordering, unrelated to offset or sign.
    q=pd.concat([a[a.common].sort_values('physical_id').head(8) for a in paths],ignore_index=True)
    check(len(q)>0,'no shared test objects')
    idx=q.xrow.to_numpy(int)
    with fits.open(f,memmap=True,character_as_bytes=True) as hdus:
        rows=hdus[1].data[idx]
        check(np.all(np.char.strip(rows['PM_SOURCE'].astype(str))=='DESI'),'non-ground Xiao rows')
        orig=np.column_stack([rows[k].astype(float) for k in ('PMRA','PMDEC','PMRA_ERR','PMDEC_ERR')])
        np.testing.assert_array_equal(q[['xE','xN','xse','xsn']].to_numpy(float),orig)
        a,d=np.radians([rows['RA'].astype(float),rows['DEC'].astype(float)])
        epoch=rows['MJD_DESI'].astype(float)
        day=epoch>50000
        if day.any():
            epoch[day]=Time(np.where(epoch[day]>2400000.,epoch[day]-2400000.5,epoch[day]),
                            scale='utc',format='mjd').tt.jyear
        de,dn=np.deg2rad((2015.5-epoch)*orig[:,:2].T/3600000.)
        # Inverse tangent plane, computed directly on longitude and latitude.
        apo=a+np.arctan2(de,np.cos(d)-dn*np.sin(d))
        dpo=np.arctan2(np.sin(d)+dn*np.cos(d),np.hypot(de,np.cos(d)-dn*np.sin(d)))
        sep=np.rad2deg(angular_separation(apo,dpo,np.deg2rad(q.ra_deg),np.deg2rad(q.dec_deg)))*3600.
        np.testing.assert_allclose(sep,q.nearest,atol=1.e-6,rtol=0)
        check(max(sep)<=1.,'separation')
    return dict(n=len(idx),source_unique=len(set(idx)),exact_old_pm=True,
                max_radius_change_arcsec=float(max(abs(sep-q.nearest))))


def stat_cross(g,f):
    use=g[g.common].copy()
    if f=='gaia':
        use=use[use.r<21.]
    pm=use[['E','N']].to_numpy(float)
    ext=use[['truthE','truthN']].to_numpy(float)
    x=use[['xE','xN']].to_numpy(float)
    out=dict(n=len(use),origins=int(use.origin.nunique()))
    if len(use)<5:
        return out
    out['reproduced_P68']=np.percentile(np.hypot(*(pm-ext).T),68)
    # Both axes represent genuine external motions, never inferred zero motion.
    e=np.arange(-45.,45.01,3.)
    w=np.arange(-30.,30.01,2.)
    out.update(pm_edges=e,residual_edges=w,floor=5,axes=[])
    for i in (0,1):
        d=pm[:,i]-ext[:,i]
        bins=[]
        for left in np.arange(-45.,45.,10.):
            mask=(pm[:,i]>=left)&(pm[:,i]<left+10)
            if mask.sum()>=20:
                m=np.median(d[mask])
                bins.append([left+5,int(mask.sum()),m,1.4826*np.median(abs(d[mask]-m))])
        obj=dict(median_rows=bins)
        for tag,y,edges in [('xy',ext[:,i],e),('resid',d,w),('xresid',x[:,i]-ext[:,i],w)]:
            h=np.histogram2d(pm[:,i],y,bins=[e,edges])[0].astype(int)
            obj[tag]=np.where(h>=5,h,0)
        out['axes'].append(obj)
    return out


def check_all(folder,xiao):
    original=folder/'science.json'
    summary=json.loads(original.read_text())
    check(summary['baseline_T']==PIN and len(summary['clusters'])==15,'wrong release or cluster set')
    for fname,digest in summary.pop('files').items():
        check(Path(fname).name==fname and sha(folder/fname)==digest,'private receipt mismatch')
    values=[]
    test=[]
    med=[]
    rows=[]
    d=Path(__file__).resolve().parent
    csv=d/'table2.csv'
    table=pd.read_csv(csv if csv.exists() else d/'kit/table2.csv')
    for i,name in enumerate(table.cluster):
        rec=summary['clusters'][name]
        if 'common' not in rec:
            continue
        pair=rec['common']
        path=folder/('private_actors_%02d.parquet'%i)
        frame=pd.read_parquet(path)
        check(hashlib.sha256('\n'.join(sorted(frame.physical_id)).encode()).hexdigest()==rec['identity_sha'],
            'actor signature')
        g=frame[frame.common].reset_index(drop=True)
        rows.append(g)
        n=int(g.on.sum())
        check(n==pair['on']['n'] and len(g)-n==pair['off']['n'],'on/off mismatch')
        if 'subtracted' not in pair:
            continue
        a=rec['area'][0][1]/rec['area'][1][1]
        weights=np.where(g.on,1.,-a)
        w=weights/weights.sum()
        centre=rec['profile']['center']
        m,ind,shared=conditional(g,w,centre)
        t=pair['subtracted']
        R=tangent(g.ra_deg,g.dec_deg,centre)
        all3=np.stack([np.einsum('n,nij,nj->i',w,R,g[cols].to_numpy(float))
                       for cols in [['xE','xN'],['pm_e','pm_n']]]+[m])
        np.testing.assert_allclose(all3,t['motion'],atol=1e-8,rtol=1e-9)
        for field,x in [('shared',shared),('independent',ind),('full',ind+shared)]:
            np.testing.assert_allclose(t['T'][field],x,atol=1e-8,rtol=1.e-8)
        test.append(np.max(np.abs(ind+shared-np.asarray(t['T']['full']))))
        if rec['qualified']:
            med.append(np.hypot(*(all3-rec['profile']['gaia']).T))
        values.append(len(g))
    if med:
        np.testing.assert_allclose(np.median(med,axis=0),summary['equal']['median_norm'],rtol=1.e-9,atol=1e-9)
    check(len(med)==summary['equal']['n'],'qualified membership')
    stars=pd.read_parquet(folder/'private_stars.parquet')
    summary['stellar_density']={}
    for name,g in stars.groupby('use'):
        row=stat_cross(g,name)
        if row['n']>=5:
            np.testing.assert_allclose(row['reproduced_P68'],summary['stars']['by_ref'][name]['all']['scores']['T']['p68'])
        summary['stellar_density'][name]=row
        rows.append(g)
    if (folder/'private_historical_ngc.parquet').is_file():
        ngc=pd.read_parquet(folder/'private_historical_ngc.parquet')
        rows.append(ngc)
        if 'matched' in summary['ngc']:
            g=ngc[ngc.on&ngc.common].reset_index(drop=True)
            tab=pd.crosstab(g.stratum,g.faint)
            scaled=tab.min(axis=1)
            target=scaled/scaled.sum()
            w=np.column_stack([g.stratum.map((target/tab[j]).fillna(0)).to_numpy()*(g.faint==j)
                               for j in [False,True]])
            for j,u in enumerate([w[:,0],w[:,1],w[:,1]-w[:,0]]):
                pm,i,s=conditional(g,u,(211.38,28.534))
                rec=summary['ngc']['matched']
                np.testing.assert_allclose(pm,rec['motion'][j][2],atol=1.e-8)
                np.testing.assert_allclose(i+s,rec['T_prediction'][j]['full'],atol=1.e-8)
    summary['readback']=dict(actors=sum(values),groups=len(test),
           covariance_max_error=max(test,default=None),sha=sha(original),
           raw_xiao=xcheck(xiao,rows),script=sha(Path(__file__)))
    return summary


def redact(x):
    if isinstance(x,dict):
        if 'n' in x and isinstance(x['n'],int) and x['n']<5 and 'names' not in x and 'ref' not in x:
            return {'n':x['n']}
        return {k:redact(v) for k,v in x.items() if k not in ['identity_sha','columns']}
    if isinstance(x,np.ndarray):
        return x.tolist()
    if isinstance(x,np.generic):
        return x.item()
    if isinstance(x,list):
        return [redact(v) for v in x]
    return x


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--xiao',type=Path,required=True)
    ap.add_argument('--dir',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True)
    a=ap.parse_args()
    check(bool(os.getenv('SLURM_JOB_ID')) and __debug__,'allocated node required')
    os.umask(0o077)
    public=redact(check_all(a.dir,a.xiao))
    with a.out.open('x') as fp:
        json.dump(public,fp,allow_nan=False,sort_keys=True,separators=(',',':'))
        fp.write('\n')
    print('stellar verification complete',public['readback'])
