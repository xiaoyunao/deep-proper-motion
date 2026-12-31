"""Paired v2.27 stellar and cluster readout. All row sets and caches are private.

The legacy MWSC/PARSEC selection is not interchangeable with the independent
cross-fitted CMD test here. Physical member weights are frozen before any fit
outcome enters the scores. The signed T product is opened strictly read-only.
"""
import argparse
import hashlib
import json
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from deep_pm.catalogue_v226 import Research, sha
from deep_pm.catalogue_v227 import Catalogue, group, transport
from deep_pm.metrics_v226 import stat
from v228_cluster import DIR, PIN, PARENT, KEY, VALUE, require, baseline

HISTORY = 'cca228c0408d53e097485d593c2ee6d818885c34006c223dc2dd29083f0a0c24'
INDEX = '9f4fbbfbec3b321c845182d40a58b7ec24116ba3a53b99f2e6d02ef8861c784b'
# R_MWSC, E(B-V), distance modulus, [Fe/H], Gaia sigma_E, sigma_N.
# Table 2, Xiao et al. https://arxiv.org/html/2405.04016v2#A2.T2, log age=10.1.
PARAMS = [
    (.07,.021,16.725,-2.155,.189,.129),(.12,.083,19.61,-2.05,.028,.026),
    (.06,.021,16.435,-1.645,.027,.027),(.25,.021,16.27,-1.75,.024,.024),
    (.15,.01,16.206,-2.15,.025,.025),(.44,.01,15.045,-1.345,.023,.022),
    (.205,0.,16.021,-1.745,.025,.024),(.44,.029,14.385,-1.145,.023,.023),
    (.47,.021,14.265,-1.445,.023,.023),(.165,.01,17.425,-1.145,.026,.027),
    (.405,.021,14.6,-2.05,.024,.024),(.125,.052,18.09,-1.52,.027,.027),
    (.35,.104,15.117,-2.05,.024,.024),(.26,.062,15.325,-1.545,.025,.024),
    (.14,.031,16.837,-1.245,.028,.027)]
PREVIOUS = {'NGC 5272':(205.548417,28.377278),'NGC 5904':(229.638417,2.081028)}
ARC = np.deg2rad(1./3600)
SEED = 2285466
VEC = [['xE','xN'],['pm_e','pm_n'],['E','N']]
TAGS = ['X','J','T']
OUTER = np.sqrt(.4**2 + .210**2 - .075**2)
COLUMNS = ('ra dec ra_deg dec_deg E N pm_e pm_n ve vn en passes status nfit runs nights run '
           'component baseline r obs_gi pointlike competition reference_used spec sd6 star origin '
           'member_sha').split()


def serialize(x):
    if isinstance(x, np.ndarray):
        return serialize(x.tolist())
    if isinstance(x, np.generic):
        return serialize(x.item())
    if isinstance(x, (list,tuple)):
        return [serialize(v) for v in x]
    if isinstance(x,dict):
        return {str(k):serialize(v) for k,v in x.items()}
    if isinstance(x,float) and not np.isfinite(x):
        return None
    return x


def save(path, record):
    payload=json.dumps(serialize(record),allow_nan=False,sort_keys=True,indent=2)+'\n'
    if path.exists():
        require(path.read_text()==payload,'receipt changed: '+path.name)
        return
    with path.open('x') as fp:
        fp.write(payload)


def log(*items):
    print(round(time.monotonic(),2),*items,flush=True)


def read(path):
    return json.loads(path.read_text())


def cache(path, sig, produce):
    """Immutable data and hash on recovery. Never accept an unfinished pair."""
    path=Path(path)
    ticket=path.with_suffix('.json')
    if ticket.exists():
        d=read(ticket)
        require(serialize(sig)==d['input'] and d['sha']==sha(path),'cache input or output changed')
        return pd.read_parquet(path),d['audit']
    require(not path.exists(),'unfinished cache lacks receipt')
    frame,audit=produce()
    frame.to_parquet(path,index=False,compression='zstd')
    save(ticket,dict(input=sig,sha=sha(path),audit=audit,n=len(frame)))
    log(path.name,len(frame))
    return frame,audit


def unit(ra,dec):
    a,d=np.deg2rad([np.asarray(ra,dtype=float),np.asarray(dec,dtype=float)])
    return np.stack((np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)),axis=-1)


def distance(ra,dec,center):
    return np.rad2deg(2*np.arcsin(np.minimum(1,np.linalg.norm(unit(ra,dec)-unit(*center),axis=1)/2)))


def coords_at(ra,dec,pm,dt):
    a,d=np.deg2rad([ra,dec])
    east=np.c_[-np.sin(a),np.cos(a),np.zeros(len(a))]
    north=np.c_[-np.cos(a)*np.sin(d),-np.sin(a)*np.sin(d),np.cos(d)]
    q=unit(ra,dec)+ARC/1000*np.asarray(dt)[:,None]*(pm[:,:1]*east+pm[:,1:]*north)
    return q/np.linalg.norm(q,axis=1)[:,None]


def fields():
    g=pd.read_csv(DIR/'table2.csv')
    require(g.cluster.tolist()==['Koposov 2','NGC 2419','NGC 4147','NGC 5024','NGC 5053','NGC 5272',
         'NGC 5466','NGC 5904','NGC 6205','NGC 6229','NGC 6341','NGC 7006','NGC 7078','NGC 7089',
         'Palomar 5'],'Table 2 order changed')
    for row,(r,ebv,dm,feh,ee,en) in zip(g.itertuples(),PARAMS):
        yield dict(name=row.cluster,center=(row.ra_deg,row.dec_deg),radius=r,
            ebv=ebv,modulus=dm,feh=feh,log_age=10.1,gaia=[row.gaia_table_E,row.gaia_table_N],
            sigma=[ee,en],published=[row.xiao_E,row.xiao_N],published_n=row.n_original,
            reach=max(r*np.sqrt(1.6**2+.99), .48 if row.cluster in [*PREVIOUS,'NGC 5466'] else 0)+.008)


def history(base):
    entry=base/'v2.26/solution.json'
    require(sha(entry)==HISTORY,'v226 history')
    old=Research(entry)
    files=old.meta['files']['history']
    h=pd.read_parquet(old.bound(files['ground']),
          columns='physical_id origin use E N xe xn jE jN ra dec external nfit'.split())
    h=h[h.use.isin(['gaia','HLC','GPS1+','cluster'])].copy().reset_index(drop=True)
    require(h.physical_id.is_unique and len(h)==1612+2808+2790+1609,'history sample')
    v=pd.read_parquet(old.bound(files['panel']),columns=['physical_id','detection_id','kind','group'])
    v=v[v.physical_id.isin(h.physical_id)]
    order=v.groupby(KEY).detection_id.apply(lambda a:hashlib.sha256('\n'.join(a).encode()).hexdigest())
    h['hist_order']=order.loc[h.physical_id].values
    h['early_group']=h.physical_id.map(v[v.kind.eq('APO/r')].groupby(KEY).group.first())
    for k,axis in enumerate('EN'):
        h['truth'+axis]=h[axis]-h[['xe','xn'][k]]
    h['early_members']=h.physical_id.map(v[v.kind.eq('APO/r')].groupby(KEY).detection_id.agg(list))
    h=h.rename(columns={k:'old'+k for k in ['E','N','ra','dec','nfit','origin']})
    return h


def old_epochs(stamp):
    stamp=np.asarray(stamp,float)
    year=np.where((stamp>=2000)&(stamp<=2040),stamp,np.nan)
    t=np.where(stamp>2400000,stamp-2400000.5,stamp)
    day=(t>=53000)&(t<=65000)
    if day.any():
        from astropy.time import Time
        year[day]=Time(t[day],format='mjd',scale='utc').tt.jyear
    return year


def xiao_rows(path,h):
    """Read FITS once for all registered patches. Raw position margin exceeds 1 arcmin."""
    from astropy.io import fits
    sig=path.stat()
    require(sig.st_size==46955050560,'unexpected Xiao V3 bytes')
    # A coarse prefilter, independent of measured PM and residuals.
    tile=np.zeros((3600,7200),bool)
    for f in fields():
        a,d=f['center']
        b=f['reach']+.08
        w=b/np.cos(np.deg2rad(abs(d)+b))
        tile[int((d+90-b)*20):int((d+90+b)*20)+1,int((a-w)*20):int((a+w)*20)+1]=True
    for u in range(-2,3):
        for v in range(-2,3):
            tile[np.clip(np.floor((h.olddec+90)*20).astype(int)+u,0,3599),
                 (np.floor(h.oldra*20).astype(int)+v)%7200]=True
    chunks=[]
    count=dict(rows=0,local=0,desi=0,epoch=0,span_check=0,gaia=0)
    with fits.open(path,memmap=True,character_as_bytes=True) as hdus:
        rows=hdus[1].data
        require(len(rows)==268314513,'unexpected V3 row count')
        keys={str(k).upper():k for k in rows.names}
        count['columns']=sorted(keys)
        for start in range(0,len(rows),500000):
            # Avoid decoding 268M FITS strings. The header is covered by file SHA.
            v=rows[start:start+500000]
            count['rows']+=len(v)
            a=np.asarray(v['RA'],float)
            d=np.asarray(v['DEC'],float)
            finite=np.isfinite(a)&np.isfinite(d)&(abs(d)<=90.)
            ii=np.flatnonzero(finite)
            ii=ii[tile[np.clip(np.floor((d[ii]+90)*20).astype(int),0,3599),
                       np.floor((a[ii]%360)*20).astype(int)%7200]]
            if not len(ii):
                continue
            count['local']+=len(ii)
            source=np.char.strip(v['PM_SOURCE'][ii].astype('U12'))
            count['gaia']+=int(np.sum(np.char.startswith(source,'GAIA')))
            ii=ii[source=='DESI']
            if not len(ii):
                continue
            count['desi']+=len(ii)
            p=np.column_stack([v[l][ii].astype(float) for l in ['PMRA','PMDEC']])
            e=np.column_stack([v[l][ii].astype(float) for l in ['PMRA_ERR','PMDEC_ERR']])
            epoch=old_epochs(v['MJD_DESI'][ii])
            good=(abs(p)<1.e5).all(1)&np.isfinite(e).all(1)&(e>0).all(1)&np.isfinite(epoch)
            i=ii[good]
            if not len(i):
                continue
            count['epoch']+=len(i)
            span=epoch[good]-(2000+(np.asarray(v['MJD_SDSS'][i],float)-51544.5)/365.25)
            count['span_check']+=int(np.sum(abs(span-v['TIME'][i])<.02))
            xyz=coords_at(a[i],d[i],p[good],2015.5-epoch[good])
            c=pd.DataFrame(dict(xrow=i+start,xra=a[i],xdec=d[i],xE=p[good,0],xN=p[good,1],
                     xse=e[good,0],xsn=e[good,1],xx=xyz[:,0],xy=xyz[:,1],xz=xyz[:,2],
                     xstamp=epoch[good],xr=np.asarray(v['MAG_R'][i],float)))
            if 'FLAG' in keys:
                c['xflag']=v['FLAG'][i].astype(str)
            if 'OBJID' in keys:
                c['xid']=v['OBJID'][i].astype(str)
            chunks.append(c)
    require((sig.st_size,sig.st_mtime_ns)==(path.stat().st_size,path.stat().st_mtime_ns),'FITS changed')
    require(chunks,'no local data in Xiao FITS')
    frame=pd.concat(chunks,ignore_index=True)
    return frame,count


def crossmatch(f,x):
    """Match J2015.5 using frozen J positions and reciprocal isolation. No PM amplitude cut."""
    u=unit(f.ra_deg,f.dec_deg)
    pos=x[['xx','xy','xz']].to_numpy()
    tree=cKDTree(pos)
    right=cKDTree(u)
    def one(sky,ref,query,back):
        d,i=query.query(sky,k=2)
        j=i[:,0]
        rd,rev=back.query(ref[j],k=2)
        ok=(rev[:,0]==np.arange(len(sky)))&(d[:,0]<=ARC)&(np.diff(d,axis=1).ravel()>.3*ARC)&(np.diff(rd,axis=1).ravel()>.3*ARC)
        return j,ok,d[:,0]/ARC,d[:,1]/ARC
    j,ok,d,d2=one(u,pos,tree,right)
    shift=unit(f.ra_deg+10./3600/np.cos(np.radians(f.dec_deg)),f.dec_deg)
    ctrl=one(shift,pos,tree,cKDTree(shift))[1]
    raw=unit(x.xra,x.xdec)
    k,valid,_,_=one(u,raw,cKDTree(raw),right)
    q=f.copy()
    q['common']=ok
    q['tight']=ok&(d<=.5)
    q['control10']=ctrl
    q['raw_recovered']=ok&valid&(j==k)
    q['nearest']=d
    q['next_nearest']=d2
    q['neighbour']=right.query(u,k=2)[0][:,1]/ARC
    for name in ['xE','xN','xse','xsn','xrow','xr','xstamp','xflag','xid','xx','xy','xz']:
        if name in x:
            q[name]=x[name].iloc[j].to_numpy().astype(object if name in ('xflag','xid') else float)
            q.loc[~ok,name]=None if name in ('xflag','xid') else np.nan
    require(q.xrow[ok].is_unique,'non-reciprocal crossmatch')
    return q


def selection_mask(base):
    p=base/'v2.4/joint/native-area/private_supported_points_40.parquet'
    doc=p.with_name('v24_native_reference_area_40_summary.json')
    if not p.exists() or not doc.exists():
        return None,None
    from pyarrow import parquet as pq
    digest=sha(p)
    require(digest==read(doc)['private_points_sha256'],'geometric opportunity changed')
    result=np.zeros((7200,14400),bool)
    for batch in pq.ParquetFile(p).iter_batches(batch_size=500000,columns=['pid','ok']):
        cell=batch.column(0).to_numpy()[batch.column(1).to_numpy(zero_copy_only=False)]
        tile,sub=np.divmod(cell,1600)
        result[(tile//360)*40+sub//40,(tile%360)*40+sub%40]=True
    return result,digest


def observed(mask,a,d):
    if mask is None:
        return np.ones(len(a),bool)
    return mask[np.clip(np.floor((np.asarray(d)+90)*40).astype(int),0,7199),
                np.floor(np.asarray(a)*40).astype(int)%14400]


def area(mask,center,limits):
    """Subdivide the inherited 0.025° area pixels to reduce ring boundary noise."""
    a,d=center
    reach=limits[-1]+.015
    w=reach/np.cos(np.radians(abs(d)+reach))
    step=1/200
    ra,dec=np.meshgrid(np.arange(a-w,a+w,step)+step/2,np.arange(d-reach,d+reach,step)+step/2)
    ra,dec=ra.ravel(),dec.ravel()
    dist=distance(ra,dec,center)
    ok=observed(mask,ra,dec)
    weight=step**2*np.cos(np.radians(dec))
    ranges=[]
    for low,high in (limits[:2],limits[2:]):
        use=(dist>=low)&(dist<high)
        ranges.append([float(weight[use].sum()), float(weight[use&ok].sum()) if mask is not None else 0.])
    return np.asarray(ranges)


def cmd(t,center,limits,alpha):
    """Held half of the sample. Assign membership using sky and observed CMD only."""
    z=t.copy()
    r=distance(z.ra_deg,z.dec_deg,center)
    on=(r>=limits[0])&(r<limits[1])
    off=(r>=limits[2])&(r<limits[3])
    even=z.physical_id.str[-1].isin(list('02468ace')).to_numpy()
    good=z.support.to_numpy(bool)&z.obs_gi.between(-.4,2.4,inclusive='left').to_numpy(bool)
    col=np.floor(5*(z.obs_gi.to_numpy(float)+.4))
    bins=[]
    selected=np.zeros(len(z),bool)
    for lo in np.arange(19.,23.,.5):
        inbin=good&z.r.between(lo,lo+.5,inclusive='left').to_numpy(bool)
        def hist(region):
            return np.bincount(col[even&region&inbin].astype(int),minlength=14)
        excess=hist(on)-alpha*hist(off)
        if np.max(excess)<=0:
            continue
        k=np.argmax(excess)
        selected|=inbin&~even&(col==k)
        bins.append([lo,round(.2*k-.4,2)])
    z['on']=on
    z['off']=off
    z['radius']=r
    z['faint']=z.r.ge(21)
    return z,selected&(on|off),bins


def values(g,center):
    m=[]
    for i,cols in enumerate(VEC):
        ra,dec=('ra','dec') if i==2 else ('ra_deg','dec_deg')
        m.append(np.einsum('nij,nj->ni',transport(g[ra].values,g[dec].values,center),g[cols].to_numpy(float)))
    return np.stack(m,axis=1)


def prediction(g,w,center,check=False):
    # Different network contributions enter a common tangent plane independently.
    out=[]
    for ix in g.groupby('component',sort=True).indices.values():
        a=g.iloc[ix]
        if np.any(w[ix]):
            out.append(group(a,w[ix],center=center))
    total={k:sum(item[k] for item in out) for k in ['motion','independent','shared','full']}
    total['networks']=len(out)
    total['se']=np.sqrt(np.diag(total['full']))
    if check:
        # Independent second implementation using direct covariance contractions.
        verify=np.zeros((2,2))
        for ix in g.groupby('component').indices.values():
            a=g.iloc[ix]
            rot=transport(a.ra.values,a.dec.values,center)
            v=rot@np.stack(a['cov']).reshape(-1,4,4)[:,1::2,1::2]@rot.transpose(0,2,1)
            shifts=np.einsum('nij,nkj->nki',rot,np.stack(a.response).reshape(-1,48,4)[:,:,1::2])
            delta=shifts-shifts.mean(1,keepdims=True)
            unit_cov=np.einsum('nki,nkj->nij',delta,delta)/47
            verify+=np.einsum('n,nij->ij',w[ix]**2,v-unit_cov)
            verify+=np.cov(np.einsum('n,nki->ki',w[ix],shifts).T)
        total['max_cov_check']=np.max(np.abs(verify-total['full']))
        np.testing.assert_allclose(verify,total['full'],rtol=1e-8,atol=1e-8)
    return total


def score_group(g,w,f,check=False):
    ref=np.asarray(f['gaia'])
    m=values(g,f['center'])
    pm=np.einsum('i,ijk->jk',w,m)
    d=pm-w.sum()*ref
    info=prediction(g,w,f['center'],check)
    np.testing.assert_allclose(info['motion'],pm[2],rtol=1e-10,atol=1e-10)
    ext=np.diag(np.asarray(f['sigma'])**2)*w.sum()**2
    s=info['full']+ext
    chi=d[2]@np.linalg.solve(s,d[2]) if np.linalg.det(s)>0 else None
    # Influence of the shared observations is unknown for Xiao. Paired sampling
    # of physical actors preserves within-member X/J/T error correlation.
    u=m-pm
    bootstrap_linear=u[:,:,0:2]*w[:,None,None]
    diff=bootstrap_linear[:,2]-bootstrap_linear[:,0]
    areas=dict(n=len(g),motion=pm,bias=d,norm=np.linalg.norm(d,axis=1),
            effective=1/(w@w),max_weight=max(abs(w)),T=info,external_cov=ext,
            T_pull=d[2]/np.sqrt(np.diag(s)),T_chi2=chi,
            member_influence_se=np.sqrt((bootstrap_linear**2).sum(0)),
            paired_T_minus_X_se=np.sqrt((diff**2).sum(0)))
    return areas


def counts(t):
    if not len(t):
        return dict(n=0)
    return dict(n=len(t),X=int(t.common.sum()),X_tight=int(t.tight.sum()),
          no_propagation_same=int(t.raw_recovered.sum()),control=int(t.control10.sum()),
          competition=int(t.competition.sum()),close_2arcsec=int((t.neighbour<2).sum()),
          support=int(t.status.eq('processed').sum()),B=int(t.passes.eq(127).sum()),
          single=int(t.runs.eq(1).sum()),baseline=t.baseline.median(),nights=t.nights.median(),
          first_runs=t.run.nunique(),nets=t.component.nunique(),r=t.r.median(),
          pointlike=int(t.pointlike.sum()))


def common_result(t,alpha,f):
    g=t[t.common].reset_index(drop=True)
    p=g.on.to_numpy(bool)
    a,b=int(p.sum()),int((~p).sum())
    delta=a-alpha*b
    sets=dict(on=counts(g[p]),off=counts(g[~p]),net=delta,common_n=a+b,
              noise=np.sqrt(a+b*alpha**2),off_count_sigma=alpha*np.sqrt(b))
    for label,mask in [('target',p),('side',~p)]:
        if mask.sum()>=5:
            u=g[mask]
            item=score_group(u,np.ones(len(u))/len(u),f)
            item['median']=np.median(values(u,f['center']),axis=0)
            sets[label]=item
    if min(a,b)<1 or a<5 or delta<=0 or not np.isfinite(alpha):
        return sets
    w=np.where(p,1.,-alpha)/delta
    sets['subtracted']=score_group(g,w,f,True)
    if b>=5:
        sets['contamination_scale']=alpha*b/delta
        sets['control_shift_per_poisson']=np.sqrt(b)*alpha/delta*(
                       sets['subtracted']['motion']-sets['side']['motion'])
    for name,k in [('bright',~g.faint),('faint',g.faint),
                   ('isolated',g.neighbour.ge(2)&~g.competition),('tight',g.tight),
                   ('central_hole',g.radius.ge(.25*f['radius']))]:
        y=g[k]
        if name=='central_hole' and 'alpha_hole' not in f:
            continue
        ah=f['alpha_hole'] if name=='central_hole' else alpha
        v=np.where(y.on,1.,-ah)
        if len(y)>=10 and v.sum()>0 and y.on.sum()>=5:
            sets[name]=score_group(y,v/v.sum(),f)
    iv=1./np.maximum(g.ve.to_numpy()+g.vn.to_numpy(),1e-12)
    # Preserve separate area normalization when weighting each region.
    iw=np.where(p,iv*a/iv[p].sum(),-iv*alpha*b/iv[~p].sum())/delta
    sets['inverse']=score_group(g,iw,f)
    sets['max_run_weight']=float(pd.Series(w).groupby(g.run).sum().abs().max())
    # Matched bright/faint member contrast, transport all terms to one centre.
    uu=balance(g,f['center'])
    if uu is not None:
        sets['balanced_target']=contrast(g,uu,f)
    return sets


def balance(g,center,axes=None):
    if not len(g):
        return None
    if axes is None:
        quadrant=2*g.ra_deg.ge(center[0]).astype(int)+g.dec_deg.ge(center[1]).astype(int)
        axes=[quadrant,g.radius.ge(float(g.loc[g.on,'radius'].median()))]
    code=pd.MultiIndex.from_arrays(axes)
    w=np.zeros((2,len(g)))
    bright=~g.faint.to_numpy(bool)
    on=g.on.to_numpy(bool)
    code=code.factorize()[0]
    for k in np.unique(code):
        choose=on&(code==k)
        n,m=(choose&bright).sum(),(choose&~bright).sum()
        if min(n,m)>0:
            w[0,choose&bright]=min(n,m)/n
            w[1,choose&~bright]=min(n,m)/m
    return w/w.sum(1)[:,None] if min(w.sum(1))>=5 else None


def contrast(g,weights,f):
    v=np.vstack([weights,weights[1]-weights[0]])
    y=values(g,f['center'])
    motion=np.einsum('ij,jkl->ikl',v,y)
    return dict(motion=motion,bias=motion[:2]-np.asarray(f['gaia']),neff=1/(v*v).sum(1),
                T_prediction=[prediction(g,w,f['center'],True) for w in v])


def opportunity(f,z,center,limits,mask):
    area_pairs=area(mask,center,limits)
    fractions=area_pairs[:,1]/area_pairs[:,0]
    ok=min(area_pairs[:,1])>0
    alpha=area_pairs[0,1]/area_pairs[1,1] if ok else 1.
    t,flag,bins=cmd(z,center,limits,alpha)
    data=dict(limits=limits,area=area_pairs,coverage=fractions,alpha=alpha if ok else None,
              mode_bins=bins,on=counts(t[t.on]),off=counts(t[t.off]),
              retained_on=counts(t[flag&t.on]),retained_off=counts(t[flag&t.off]),qualified=False)
    if not ok:
        data['reason']='no observed angular support for both annuli'
        return data,t[flag]
    harea=area(mask,center,[.25*f['radius'],*limits[1:]])
    geometry=dict(f,center=center,alpha_hole=harea[0,1]/harea[1,1])
    sample=t[flag].copy()
    # Freeze IDs, signed weights and arm before opening motions for comparison.
    data['identity_sha']=hashlib.sha256('\n'.join(sorted(sample.physical_id)).encode()).hexdigest()
    common=common_result(sample,alpha,geometry)
    data['common']=common
    data['qualified']=bool(min(fractions)>=.5 and 'subtracted' in common and
             common['on']['n']>=30 and common['net']>4*common['noise'])
    if not data['qualified']:
        data['reason']='insufficient geometry, side count or independent CMD contrast'
    if len(sample)>=5 and sample.on.sum()>=5:
        y=sample[sample.on]
        data['native_T_target']=prediction(y,np.ones(len(y))/len(y),center)
    return data,sample


def decode_photo(value):
    """v2.5 SDSS SAS tuples and resolved PhotoObjID keys."""
    text=str(value).strip()
    if text.startswith('SDSS:'):
        text=text[5:]
    if text.isdigit():
        raw=int(text)
        if raw>0 and ((raw>>32)&65535)>0 and 1<=((raw>>29)&7)<=6:
            return raw&(((1<<59)-1)^(1<<28))
    elif len(text.split(':'))==4 and all(x.isdigit() for x in text.split(':')):
        run,cc,field,obj=map(int,text.split(':'))
        if 1<=run<=65535 and 1<=cc<=6 and 0<=field<4096 and 0<=obj<65536:
            return (301<<48)|(run<<32)|(cc<<29)|(field<<16)|obj
    return None


def links(g,h):
    z=g[g.common].copy()
    if 'xid' not in z:
        return dict(n=len(z),error='Xiao SDSS objID unavailable')
    early=h.set_index(KEY).early_members
    known=shared=0
    for pid,val in zip(z.physical_id,z.xid):
        cand=decode_photo(val)
        if cand is not None:
            known+=1
            shared+=int(cand in {decode_photo(k) for k in early[pid]})
    return dict(n=len(z),decoded=known,shared=shared)


def exclusions(b,h,missing):
    """Read just the expected parent buckets, including the amendment bucket."""
    import duckdb
    if not len(missing):
        return []
    release=read(b/'v2.23/release.json')
    sel=h[h.physical_id.isin(missing)].copy()
    require(len(sel)==len(missing),'NGC lost key')
    with duckdb.connect() as db:
        db.execute("set threads=2;set memory_limit='2GB';set max_temp_directory_size='0B'")
        db.register('wanted',sel[['physical_id','oldorigin']])
        ix=[int(k[0]) for k in db.sql('select distinct hash(oldorigin)%32 from wanted').fetchall()]
        out=[]
        buckets=sorted(set(ix+[32]))
        for i in buckets+[k for k in range(33) if k not in buckets]:
            p=b/'v2.23/index'/('%02d.parquet'%i)
            reg=release['partitions'][i]
            require(p.stat().st_size==reg['bytes'],'v223 size')
            db.read_parquet(str(p)).create_view('quality',replace=True)
            local=db.sql("""select physical_id,scan_zone,mode,status,primary_sample
                    from quality semi join wanted using(physical_id)""").df()
            if len(local):
                require(sha(p)==reg['sha'],'v223 index SHA')
                out.append(local)
            if sum(map(len,out))==len(missing):
                break
    if not out:
        return [dict(reason='not found in J index',n=len(missing))]
    y=pd.concat(out)
    require(y.physical_id.is_unique and len(y)==len(missing),'nonunique J attrition')
    require(bool((y.primary_sample==(y.scan_zone.eq(3)&y['mode'].eq('joint_multi_epoch'))).all()),
            'primary definition changed')
    return y.groupby(['scan_zone','mode','status','primary_sample'],dropna=False).size().reset_index(name='lost').to_dict('records')


def panel_order(z,b):
    """Re-read only the visits for NGC lookup partitions, by signed input."""
    import pyarrow.parquet as pq
    book=Catalogue(b/'v2.27/release.json')
    require(book.signature==PIN,'wrong input')
    old=Research(b/'v2.26/solution.json')
    prior=old.index.set_index(KEY).loc[z.physical_id,'member_sha']
    hits=[]
    sizes=0
    for part,r in z.groupby('partition'):
        d=book.bound(part).parent
        require(sha(d/'read.json')==book.records[part]['input'],'read receipt')
        path=d/'visits.parquet'
        require(sha(path)==read(d/'read.json')['panel'],'visits hash')
        sizes+=path.stat().st_size
        for block in pq.ParquetFile(path).iter_batches(batch_size=65536,
              columns=[KEY,'detection_id'],use_threads=False):
            h=block.to_pandas(use_threads=False)
            take=h[h.physical_id.isin(r.physical_id)]
            if len(take):
                hits.append(take)
    a=pd.concat(hits,ignore_index=True)
    require(a.detection_id.is_unique and set(a.physical_id)==set(z.physical_id),'visits IDs')
    vv=a.groupby(KEY,sort=False).detection_id
    ordered=vv.apply(lambda q:hashlib.sha256('\n'.join(q).encode()).hexdigest())
    canonical=vv.apply(lambda q:hashlib.sha256(json.dumps(sorted(map(str,q)),
                      separators=(',',':')).encode()).hexdigest())
    require(np.array_equal(ordered.reindex(z.physical_id),z.member_sha),'v227 order signature')
    require(np.array_equal(vv.size().reindex(z.physical_id),z.nfit),'v227 counts')
    return dict(partitions=int(z.partition.nunique()),visits=int(len(a)),bytes=sizes,
                matches_order=int(len(ordered)),same_sets=int((canonical.reindex(prior.index)==prior).sum()))


def historical_ngc(g,b,pre):
    entry=b/'v2.23/release.json'
    p=b/'v2.23/private_cluster_check.parquet'
    require(sha(entry)==PARENT and sha(p)==read(entry)['files']['v2.23/private_cluster_check.parquet'],'mask')
    prior=pd.read_parquet(p,columns=[KEY,'on','faint','stratum','primary_sample'])
    h=prior.merge(g,on=KEY,validate='1:1',how='left')
    missing=h.status.isna()
    result={'missing':int(missing.sum()),'outside_A':int((missing&~h.primary_sample).sum())}
    result['parent_reasons']=exclusions(b,pre,h.loc[missing,KEY])
    h=h[~missing].copy()
    u=pre.set_index(KEY).loc[h.physical_id]
    result['same_member_order']=int(np.sum(u.hist_order.to_numpy()==h.member_sha.to_numpy()))
    result['links']=links(h,pre)
    result['membership']=panel_order(h,b)
    result['delta_T_max']=abs(h[['E','N']].to_numpy()-u[['oldE','oldN']].to_numpy()).max(axis=0)
    s=h.copy()
    s[['E','N']]=u[['oldE','oldN']].to_numpy()
    from v228_cluster import estimate
    # Keep PM point estimates only. Historical formal errors are independent products.
    hist=estimate(s,None)
    result['old_T_overlap']={tag:obj['motion'] for tag,obj in hist.get('sets',{}).items()}
    result['old_T_overlap_counts']=[int((s.on&~s.faint).sum()),int((s.on&s.faint).sum())]
    result['actual_hit']=len(h)
    result['same_member_counts']=int(np.sum(u.oldnfit.to_numpy()==h.nfit.to_numpy()))

    result['on']=counts(h[h.on])
    result['side']=counts(h[~h.on])
    for tag in ['on','side']:
        for label,k in [('bright',~h.faint),('faint',h.faint)]:
            result[tag+'_'+label]=counts(h[k & h.on.eq(tag=='on')])
    q=h[h.common].copy().reset_index(drop=True)
    ctr=(211.38,28.534)
    f=dict(center=ctr,gaia=VALUE,sigma=[0.,0.])
    for label,axes in [('matched',[q.stratum]),('scan',[q.stratum,q.run]),
                       ('color',[q.stratum,np.floor(q.obs_gi.fillna(-10.)/.5)]),
                       ('timing',[q.stratum,q.runs,np.floor(q.baseline/2)])]:
        w=balance(q,ctr,axes)
        if w is not None:
            result[label]=contrast(q,w,f)
    if len(q):
        on=q.on.to_numpy(bool)
        faint=q.faint.to_numpy(bool)
        for tag,mask in [('target',on),('background',~on)]:
            if np.sum(mask&faint)>=5 and np.sum(mask&~faint)>=5:
                w=np.array([mask&~faint,mask&faint],float)
                result[tag]=contrast(q,w/w.sum(1)[:,None],f)
        if 'matched' in result:
            result['bias_to_table']=result['matched']['motion'][:2]-[-5.342,-.822]
    return result,h


def overall(records):
    names=[k for k,v in records.items() if v.get('qualified')]
    out=dict(names=names,n=len(names),seed=SEED)
    if not names:
        return out
    q=[records[k]['common']['subtracted'] for k in names]
    a=np.stack([item['norm'] for item in q])
    out.update(median_norm=np.median(a,axis=0),rms_norm=np.sqrt(np.mean(a*a,axis=0)),
               better_T=int(np.sum(a[:,2]<a[:,0])),bias=np.median([item['bias'] for item in q],axis=0),
               standardized_T=np.median([item['T_pull'] for item in q],axis=0),
               coverage_T=[np.mean([item['T_chi2']<=-2*np.log(alpha) for item in q]) for alpha in (.32,.05)])
    if len(names)>1:
        rng=np.random.default_rng(SEED)
        samples=a[rng.integers(0,len(a),size=(4000,len(a)))]
        med=np.median(samples,axis=1)
        loo=np.stack([np.median(np.delete(a,i,axis=0),axis=0) for i in range(len(a))])
        out.update(CI=np.quantile(med,[.025,.975],axis=0),
                   T_minus_X_95=np.quantile(med[:,2]-med[:,0],[.025,.975]),
                   leave_one_out_T_minus_X=loo[:,2]-loo[:,0])
    return out


def stellar_report(frame):
    frame=frame.copy().reset_index(drop=True)
    truth=frame[['truthE','truthN']].to_numpy()
    valid=(frame.use!='gaia')|frame.r.lt(21)
    scores={}
    for name,q in [('all',valid),('bright',valid&frame.r.lt(21)),
                   ('21',valid&frame.r.ge(21)&frame.r.lt(22)),
                   ('22',valid&frame.r.ge(22)&frame.r.lt(23))]:
        rows=frame[q]
        item=counts(rows)
        scores[name]=item
        if len(rows)>=5:
            item['native_T']=stat(rows[['E','N']].to_numpy()-truth[q])
        rows=rows[rows.common].reset_index(drop=True)
        if len(rows)<5:
            continue
        ext=np.stack(rows.external).reshape(-1,2,2)
        vt=np.column_stack([rows.ve,rows.en,rows.en,rows.vn]).reshape(-1,2,2)
        diff=np.stack([rows[cols].to_numpy(float)-rows[['truthE','truthN']].to_numpy() for cols in VEC],1)
        item['scores']={tag:stat(diff[:,i],vt+ext if i==2 else None) for i,tag in enumerate(TAGS)}
        keys,levels=pd.factorize(rows.origin)
        item['origins']=len(levels)
        item['median_first_scan']=int(rows.run.value_counts().max()) if rows.run.notna().any() else 0
        if len(levels)>1:
            from deep_pm.metrics_v226 import bootquant
            rng=np.random.default_rng(SEED)
            draws=rng.multinomial(len(levels),np.full(len(levels),1./len(levels)),1200)
            pm=np.linalg.norm(diff,axis=-1)
            vals=np.stack([bootquant(pm[:,i],keys,draws,p=.68) for i in range(3)]).T
            item['origin_X_minus_T_95']=np.quantile(vals[:,0]-vals[:,2],[.025,.975])
            item['origin_X_ratio_95']=np.quantile(100*(1-vals[:,2]/vals[:,0]),[.025,.975])
    return scores


def stellar_readout(cat,h,x,folder):
    panel=h[h.use!='cluster'].copy()
    z=cat.query(physical_id=panel.physical_id.to_numpy(),columns=COLUMNS)
    z=panel.merge(z,on=KEY,validate='1:1')
    missed=z.status.eq('not_processed')
    u=z[~missed].copy()
    same=u.oldnfit.eq(u.nfit)
    summary=dict(hits=len(u),missing=z[missed].use.value_counts().to_dict(),
                 same_member_order=int(u.member_sha.eq(u.hist_order).sum()),
                 same_exposure_counts=int(same.sum()),
                 max_delta_T=abs(u[['E','N']].to_numpy()-u[['oldE','oldN']].to_numpy()).max())
    # Compare common X,T,J to identical observational truth. Gaia shares
    # upstream WCS anchors and only enters below observed r=21.
    z=crossmatch(u,x)
    summary['by_ref']={name:stellar_report(t) for name,t in z.groupby('use')}
    summary['links']={name:links(t,h) for name,t in z.groupby('use')}
    return z,summary


def index_check(base,frame):
    root=base/'v1.7/meeting-2e4a04a'
    path=root/'private_xiao_epoch_index.npz'
    receipt=path.with_name('xiao_epoch_index_receipt.json')
    if not path.is_file() or not receipt.is_file():
        return dict(status='absent')
    require(sha(path)==INDEX==read(receipt)['output_sha256'],'legacy index changed')
    with np.load(path,allow_pickle=False) as data:
        source=data['external']
        ids=frame.loc[frame.common,'xrow'].to_numpy(np.int64)
        hit=np.flatnonzero(np.isin(source,ids,kind='sort'))
        ind=source[hit]
        del source
        measured=frame.loc[frame.common].set_index('xrow').loc[ind]
        delta=lambda x: float(np.max(abs(x))) if len(x) else None
        return dict(status='indexed',sha=INDEX,n=len(ids),indexed=len(ind),
             max_delta_pm=delta(data['pm'][hit]-measured[['xE','xN']].to_numpy()),
             max_delta_xyz=delta(data['xyz'][hit]-measured[['xx','xy','xz']].to_numpy()))


def run(a):
    cat=Catalogue(a.entry)
    require(cat.signature==PIN,'T entry')
    b=cat.root.parent
    fits=a.xiao or b.parent/'proper_motion/desipm.fits'
    out=a.out
    out.mkdir(mode=0o700,parents=True,exist_ok=True)
    pre=history(b)
    log('history',len(pre))
    stat0=fits.stat()
    mask,sig=selection_mask(b)
    source,inputs=cache(out/'private_x.parquet',dict(size=stat0.st_size,m=stat0.st_mtime_ns,
              cuts=1,history=HISTORY,table=sha(DIR/'table2.csv')),lambda:xiao_rows(fits,pre))
    cn=cKDTree(source[['xx','xy','xz']].to_numpy())
    log('xiao local rows',len(source))
    result=dict(table=baseline(),mask=sig,Xiao=inputs,baseline_T=PIN,history=HISTORY,
          order=TAGS,units='mas/yr',alpha='v24 native mask and spherical annulus',
          external_reverse='within historical external sample only',
          arm='A selected 19<=r<23, odd ID, even-training observed CMD. No speed cuts.',
          clusters={},legacy_geometry={},code=sha(__file__),files={})
    for i,f in enumerate(fields()):
        name=f['name']
        dest=out/('private_cut_%02d.parquet'%i)
        a0,d0=f['center']
        reach=f['reach']
        w=reach/np.cos(np.radians(abs(d0)+reach))
        box=(a0-w,a0+w,d0-reach,d0+reach)
        def sky():
            frame=cat.query(bounds=box,columns=COLUMNS+['cov','response'])
            if not len(frame):
                return frame,dict(n=0)
            frame=frame[distance(frame.ra_deg,frame.dec_deg,f['center'])<reach].reset_index(drop=True)
            return frame,dict(n=len(frame),box=box)
        t,_=cache(dest,dict(center=f['center'],box=box,T=PIN),sky)
        if not len(t):
            result['clusters'][name]=dict(reason='no joint T positions',qualified=False,profile=f)
            continue
        sub=source.iloc[cn.query_ball_point(unit(a0,d0),(reach+.03)*np.pi/180)]
        if not len(sub):
            result['clusters'][name]=dict(reason='no Xiao ground position',qualified=False,n=len(t),profile=f)
            continue
        z=crossmatch(t,sub)
        z['support']=observed(mask,z.ra_deg,z.dec_deg)
        r=f['radius']
        stats,selected=opportunity(f,z,f['center'],np.array([.1,1.,1.6,np.sqrt(1.6**2+.99)])*r,mask)
        stats['profile']=f
        result['clusters'][name]=stats
        if name in PREVIOUS:
            result['legacy_geometry'][name]=opportunity(f,z,PREVIOUS[name],[.075,.210,.400,OUTER],mask)[0]
        if name=='NGC 5466':
            result['ngc'],frame=historical_ngc(z,b,pre)
            result['index']=index_check(b,frame)
            cache(out/'private_historical_ngc.parquet',dict(T=PIN,mask=PARENT,code=sha(__file__)),
                  lambda:(frame,dict(n=len(frame))))
        cache(out/('private_actors_%02d.parquet'%i),dict(T=PIN,src=sha(dest),code=sha(__file__)),
              lambda:(selected,dict(n=len(selected))))
        log(name,'checked')
    result['equal']=overall(result['clusters'])
    save(out/'groups.json',{k:v for k,v in result.items() if k!='files'})
    stars,audit=cache(out/'private_stars.parquet',dict(T=PIN,h=HISTORY,x=sha(out/'private_x.parquet'),
              code=sha(__file__)),lambda:stellar_readout(cat,pre,source,out))
    result['stars']=audit
    require(Catalogue(a.entry).signature==PIN and (stat0.st_size,stat0.st_mtime_ns)==(fits.stat().st_size,
            fits.stat().st_mtime_ns),'input changed')
    result['files']={p.name:sha(p) for p in sorted(out.glob('*.parquet'))}
    save(out/'science.json',result)
    log('complete',sha(out/'science.json'))


def self_test():
    rng=np.random.default_rng(SEED)
    f=list(fields())[2]
    n=800
    a,d=f['center']
    xy=rng.uniform(-.05,.05,size=(n,2))
    t=pd.DataFrame(dict(physical_id=['%064x'%i for i in range(n)],
        ra=a+xy[:,0],dec=d+xy[:,1],pm_e=1.,pm_n=2.,component=0,status='processed',
        runs=2,nights=2,run=1,competition=False,pointlike=True,passes=127,baseline=12,
        support=True,r=rng.uniform(19,23,n),obs_gi=.3,E=2.,N=3.,ve=1.,vn=1.,en=0.))
    t['ra_deg'],t['dec_deg']=t.ra,t.dec
    t['cov']=[np.eye(4).ravel()]*n
    t['response']=[rng.normal(size=(48,4)).ravel()*.05 for _ in range(n)]
    xyz=unit(t.ra,t.dec)
    x=pd.DataFrame(dict(xx=xyz[:,0],xy=xyz[:,1],xz=xyz[:,2],xra=t.ra,xdec=t.dec,xE=1.,xN=2.,
                    xse=2.,xsn=2.,xr=t.r,xstamp=2015.,xrow=np.arange(n)))
    z=crossmatch(t,x)
    z.loc[:20,'ra_deg']+=.1
    z.loc[:20,'ra']+=.1
    m=np.ones((7200,14400),bool)
    out,selected=opportunity(f,z,f['center'],[.006,.06,.096,.113],m)
    require(out['qualified'] and out['common']['subtracted']['T']['max_cov_check']<1e-10,'synthetic group')
    require(overall({'x':out,'y':out})['n']==2,'paired')
    z['truthE']=z['truthN']=0.
    z['use']='HLC'
    z['external']=[np.eye(2).ravel()]*n
    z['origin']=np.arange(n)%4
    json.dumps(serialize(stellar_report(z)),allow_nan=False)
    log('synthetic cluster and star tests passed')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--entry',type=Path)
    ap.add_argument('--xiao',type=Path)
    ap.add_argument('--out',type=Path)
    ap.add_argument('--self-test',action='store_true')
    args=ap.parse_args()
    os.umask(0o077)
    if args.self_test:
        self_test()
    else:
        require(bool(os.getenv('SLURM_JOB_ID')) and __debug__,'allocated node required')
        run(args)
