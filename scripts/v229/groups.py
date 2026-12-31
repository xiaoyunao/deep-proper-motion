"""v2.29 §5. Frozen odd-arm CMD, matched positions, signed errors and held historical members.
On a private Slurm node run python -Bu groups.py [verify]. No plot dependency.
"""
import hashlib
import json
import os
from pathlib import Path
import sys
import time
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.spatial import cKDTree
from scipy.stats import norm
from v228_stars import (ARC, PIN, PARENT, KEY, VALUE, fields, selection_mask, distance, observed,
                        values, prediction, area, balance, save, sha, read, cmd, unit, Catalogue, require)
from v228_stars_check import conditional, tangent
from v228_ngc_side import OLD, CENTER, LIMITS, EXTERNAL

SEED=229
NBOOT=2000
ANCHORS={'native':13,'common':7,'point':10}
ORDER=['X','J','T']
SIGNAL=['NGC 4147','NGC 5024','NGC 5053','NGC 5466','NGC 7078','NGC 7089','Palomar 5']
EDGES={'r':np.arange(19.,23.01,.5),'colour':np.linspace(-.4,2.4,15)}
COUNTS={}
PS=Path(os.environ['b'])
OUT=Path(os.environ['v'])
PRIVATE=OUT/'groups'
PUBLIC=OUT/'public'
CACHE=PS/'v2.28/stellar'
SEAL=CACHE/'science.json'
REPORT=read(SEAL)
require(REPORT['baseline_T']==PIN and sha(PS/'v2.27/release.json')==PIN,'frozen T')
require(sha(PS/'v2.23/release.json')==PARENT,'frozen identity')
PRIVATE.mkdir(mode=0o700,parents=True,exist_ok=True)
PUBLIC.mkdir(mode=0o700,parents=True,exist_ok=True)


def load(file,columns=None):
    path=CACHE/file
    require(sha(path)==REPORT['files'][file],'v228 mismatch '+file)
    return pd.read_parquet(path,columns=columns)


def emit(name,rows):
    p=PUBLIC/(name+'.csv')
    frame=pd.DataFrame(rows)
    assert not frame.empty
    text=frame.to_csv(index=False,na_rep='')
    if p.exists(): require(p.read_text()==text,'existing file changed '+name)
    else:
        with p.open('x') as f:
            f.write(text)
    COUNTS[p.name]={'rows':len(frame),'sha256':sha(p)}


def gaia_window():
    """Gaia substitutions were not retained by the DESI-only extraction. Collect raw coordinates only."""
    out=PRIVATE/'alt.parquet'
    stamp=PRIVATE/'alt.json'
    from astropy.io import fits
    xfile=Path(os.environ.get('XIAO',PS.parent/'proper_motion/desipm.fits'))
    st=xfile.stat()
    key=[st.st_size,st.st_mtime_ns,PIN]
    if stamp.exists():
        rec=read(stamp)
        require(key==rec['key'] and sha(out)==rec['hash'],'Gaia substitution cache integrity')
        return pd.read_parquet(out)
    old=read(CACHE/'private_x.json')['input']
    require([old['size'],old['m']]==key[:2],'unrecognized X catalogue')
    tiles=np.zeros((3600,7200),bool)
    for f in fields():
        a,d=f['center']
        b=f['reach']+.08
        w=b/np.cos(np.deg2rad(abs(d)+b))
        tiles[int((d+90-b)*20):int((d+90+b)*20)+1,int((a-w)*20):int((a+w)*20)+1]=True
    hits=[]
    count=0
    with fits.open(xfile,memmap=True,character_as_bytes=True) as hdus:
        rows=hdus[1].data
        require(len(rows)==268314513,'X denominator')
        # Short buffered reads of only RA, Dec and published source kind.
        # Reopen via separate raw reads, avoiding a 47 GB working set.
        start=hdus[1].fileinfo()['datLoc']
        dtype=rows.dtype
        for col in ('RA','DEC','PM_SOURCE'):
            assert hdus[1].columns[col].bscale in (None,1) and hdus[1].columns[col].bzero in (None,0)
        assert dtype.itemsize==hdus[1].header['NAXIS1']
        with xfile.open('rb') as fp:
            fp.seek(start)
            for i in range(0,len(rows),500000):
                v=np.fromfile(fp,dtype=dtype,count=min(len(rows)-i,500000))
                count+=len(v)
                a=np.asarray(v['RA'],float); d=np.asarray(v['DEC'],float)
                if i==0:
                    np.testing.assert_allclose(a[:4096],rows[:4096]['RA'],equal_nan=True)
                    np.testing.assert_allclose(d[:4096],rows[:4096]['DEC'],equal_nan=True)
                k=np.flatnonzero(np.isfinite(a)&np.isfinite(d)&(abs(d)<=90))
                k=k[tiles[np.clip(np.floor((d[k]+90)*20).astype(int),0,3599),
                          np.floor((a[k]%360)*20).astype(int)%7200]]
                cat=np.char.strip(v['PM_SOURCE'][k].astype('U12'))
                g=k[np.char.startswith(np.char.upper(cat),'GAIA')]
                if len(g):hits.append(np.column_stack((a[g],d[g])))
    require(count==268314513 and st.st_mtime_ns==xfile.stat().st_mtime_ns,'X input')
    z=pd.DataFrame(np.concatenate(hits),columns=['a','d'])
    assert not out.exists()
    z.to_parquet(out,index=False)
    save(stamp,dict(key=key,hash=sha(out),rows=count,gaia=len(z)))
    print('Gaia native coordinate diagnostic',count,len(z),flush=True)
    return z


def angle(a,d,center):
    ra=(np.asarray(a)-center[0])*np.cos(np.deg2rad(center[1]))
    dec=np.asarray(d)-center[1]
    return np.arctan2(dec,ra)%(2*np.pi)


def sectors(mask,center,limits):
    a,d=center;reach=limits[-1]+.015
    w=reach/np.cos(np.deg2rad(abs(d)+reach));step=.005
    ra,dec=np.meshgrid(np.arange(a-w,a+w,step)+step/2,np.arange(d-reach,d+reach,step)+step/2)
    ra=ra.ravel();dec=dec.ravel()
    dist=distance(ra,dec,center)
    sec=np.floor(angle(ra,dec,center)*2/np.pi).astype(int)
    use=observed(mask,ra,dec)
    area0=step**2*np.cos(np.deg2rad(dec))
    vals=[]
    for lo,hi in [limits[:2],limits[2:]]:
        q=use&(dist>=lo)&(dist<hi)
        vals.append(np.bincount(sec[q],weights=area0[q],minlength=4))
    return np.array(vals)


def v2(prefix,v):
    return {prefix+'_E':v[0],prefix+'_N':v[1]}


def mat(prefix,c):
    assert np.allclose(c,c.T,atol=1e-9)
    return {prefix+'_EE':c[0,0],prefix+'_EN':c[0,1],prefix+'_NN':c[1,1]}


def wstats(w):
    a=np.abs(w)
    return dict(n_nonzero=int((a>0).sum()),effective=1/(w@w),maximum=a.max(),l1=a.sum())


def cluster_boot(g,w,y):
    res={}
    # Within a small cluster RING8 may be singular. Four matched sectors
    # give a separate sensitivity. Use the same counts in all methods and annuli.
    for axis in ['ring8','quad','origin','run']:
        block=pd.factorize(g[axis],sort=True)[0]
        if min(block)<0:continue
        nb=1+int(block.max())
        mass=np.bincount(block,weights=abs(w))
        res[axis+'_support']=nb
        res[axis+'_effective']=mass.sum()**2/(mass@mass)
        res[axis+'_largest']=mass.max()/mass.sum()
        if nb<2:continue
        vals=np.column_stack(((w[:,None,None]*y).reshape(len(g),-1),w))
        t=np.zeros((nb,7))
        np.add.at(t,block,vals)
        res[axis+'_valid']=0
        rng=np.random.default_rng(SEED)
        pulls=rng.multinomial(nb,np.ones(nb)/nb,NBOOT)@t
        use=pulls[:,6]>1.e-8
        res[axis+'_valid']=int(use.sum())
        z=pulls[use,:6].reshape(-1,3,2)/pulls[use,6,None,None]
        for j,name in [(0,'T_X'),(1,'T_J')]:
            if (not g.common.all() and j==0) or len(z)<100 or not np.all(np.isfinite(z[:,j])):continue
            dif=z[:,2]-z[:,j]
            label=name+'_'+axis
            res.update(v2(label+'_lo',np.quantile(dif,.025,axis=0)))
            res.update(v2(label+'_hi',np.quantile(dif,.975,axis=0)))
            res.update(mat(label+'_sensitivity',np.cov(dif.T)))
    return res


def row_model(g,w,f,base,label,methods,bootstrap=False):
    y=values(g,f['center'])
    assert np.isfinite(y[:,1:]).all()
    r=dict(base,variant=label,**wstats(w))
    r['networks']=g.loc[w!=0,'component'].nunique()
    r['first_run_peak']=float(pd.Series(w).groupby(g.run.to_numpy()).sum().abs().max())
    r['first_runs']=g.loc[w!=0,'run'].nunique()
    r['ring8_cells']=int(g.loc[w!=0,'ring8'].nunique())
    # Background uncertainty from changing the target-to-side normalization.
    p=g.on.to_numpy(bool)
    if label=='net' and (~p).sum()>0:
        scale=-w[~p].sum()
        effect=(w@y[:,2]-y[~p,2].mean(axis=0))*scale/np.sqrt((~p).sum())
        r.update(v2('one_poisson_side',effect))
    pm=np.einsum('n,nij->ij',w,y)
    info=prediction(g,w,f['center'])
    np.testing.assert_allclose(pm[2],info['motion'],atol=1.e-8)
    ext=np.diag(np.square(f['sigma']))
    pred=info['full']+ext
    d=pm-np.asarray(f['gaia'])
    for tag,idx in methods:
        r.update(v2(tag,pm[idx]));r.update(v2(tag+'_bias',d[idx]))
        r[tag+'_norm']=np.linalg.norm(d[idx])
        incidence=(y[:,idx]-pm[idx])*w[:,None]
        r.update(mat(tag+'_member',incidence.T@incidence))
        r[tag+'_max_influence']=np.linalg.norm(incidence,axis=1).max()
    r.update(mat('external',ext))
    for tag in ('independent','shared','full'):
        r.update(mat('T_'+tag,info[tag]))
    r['T_chi2']=d[2]@np.linalg.solve(pred,d[2])
    r['T_inc68']=int(r['T_chi2']<=-2*np.log(.32))
    r['T_inc95']=int(r['T_chi2']<=-2*np.log(.05))
    if len(methods)==3:
        # X publishes only two marginal sigmas. This is a diagonal, independent benchmark.
        rot=tangent(g.ra_deg,g.dec_deg,f['center'])
        sx=np.einsum('nij,nj,nkj->ik',rot,(w[:,None]*g[['xse','xsn']].to_numpy())**2,rot)
        r.update(mat('X_diagonal',sx))
        tx=np.sqrt(np.diag(sx));tt=np.sqrt(np.diag(info['full']))
        r.update(v2('T_X_sd_min',abs(tt-tx)));r.update(v2('T_X_sd_max',tt+tx))
    if bootstrap:r.update(cluster_boot(g,w,y))
    return r


def match_audit(t,x,gaia):
    u=unit(t.ra_deg,t.dec_deg);qx=x[['xx','xy','xz']].values
    a,j=cKDTree(qx).query(u,k=2)
    back,k=cKDTree(u).query(qx[j[:,0]],k=2)
    near=a[:,0]<=ARC
    mutual=near&(k[:,0]==np.arange(len(t)))
    unique=mutual&((a[:,1]-a[:,0])>.3*ARC)&((back[:,1]-back[:,0])>.3*ARC)
    t=t.copy()
    t['xnear']=near;t['mutual']=mutual;t['common']=unique
    t['xgaia']=gaia.query(u)[0]<=ARC
    t['neighbour']=cKDTree(u).query(u,k=2)[0][:,1]/ARC
    return t


def layers(g):
    return dict(native=g,common=g.loc[g.common],point=g.loc[g.common&g.pointlike])


def grade(g,alpha,fraction):
    n=int(g.on.sum());m=len(g)-n
    net=n-alpha*m;noise=np.sqrt(n+alpha**2*m)
    z=net/noise if noise else np.nan
    why=[]
    if min(fraction)<.5:why.append('area')
    if n<30:why.append('on')
    if m==0:why.append('off')
    if not z>4:why.append('Z')
    return dict(n_on=n,n_off=m,net_n=net,poisson_noise=noise,Z=z,
                passed=int(not why),failure='+'.join(why) or 'none')


def profile(t,sample,f,alpha,emitters):
    c=f['name'];p=t.on.to_numpy(bool)
    good=t.support&t.r.ge(19)&t.r.lt(23)&t.obs_gi.ge(-.4)&t.obs_gi.lt(2.4)
    odd=~t.physical_id.str[-1].isin(list('02468ace'))
    for tag,mask in [('on',p),('off',t.off.to_numpy(bool))]:
        for stage,where in [('in_A',mask),('opportunity',mask&t.support),('photometry',mask&good),
                             ('odd_evaluation',mask&good&odd),('CMD',mask&t.chosen),
                             ('X_in_1',mask&t.chosen&t.xnear),('mutual',mask&t.chosen&t.mutual),
                             ('common',mask&t.chosen&t.common),('point',mask&t.chosen&t.common&t.pointlike)]:
            g=t.loc[where]
            emitters['flow'].append(dict(cluster=c,arm=tag,stage=stage,n=len(g),
                 single=g.runs.eq(1).sum(),multi=g.runs.gt(1).sum(),nights_ge2=g.nights.ge(2).sum(),
                 run_count=g.run.nunique(),supported=g.status.eq('processed').sum(),
                 competing=g.competition.eq(True).sum(),near=g.neighbour.lt(2).sum(),B=g.passes.eq(127).sum(),
                 raw_Gaia_near=g.xgaia.sum(),Gaia_without_common=(g.xgaia&~g.common).sum(),
                 first_no_star=((g.passes.astype(int)&123)==123).sum()))
        for layer,g in [('odd',t[mask&good&odd])]+[(k,z[z.on.eq(tag=='on')]) for k,z in layers(sample).items()]:
            h=np.histogram2d(g.r,g.obs_gi,bins=(EDGES['r'],EDGES['colour']))[0].astype(int)
            assert h.sum()==len(g)
            emitters['cmd'].append(dict(cluster=c,arm=tag,layer=layer,n=len(g),visible=int(h[h>=5].sum()),
                     suppressed=int(h[(h>0)&(h<5)].sum()),counts=np.where((h>0)&(h<5),-1,h)))
    for layer,g in layers(sample).items():
        fields={'mag':np.floor((g.r-19)*2),'gi':np.floor((g.obs_gi+.4)/.4),
                'radius':np.floor(g.radius/f['radius']*4),'sector':g.quad,
                'neighbour':np.searchsorted([2,5,10],g.neighbour,side='right'),
                'runs':np.minimum(g.runs,3),'nights':np.searchsorted([2,5,10],g.nights,side='right'),
                'competition':g.competition.astype(int),'status':g.status,'point':g.pointlike.astype(int),
                'ref':g.reference_used.astype(int),'quality':g.passes.eq(127).astype(int)}
        for k,z in fields.items():
            for val,u in g.groupby(z,dropna=False):
                a=int(u.on.sum());b=len(u)-a
                emitters['counts'].append(dict(cluster=c,layer=layer,group=k,bin=val,n_on=a,n_off=b,
                                               count_difference=a-alpha*b))


def cluster(i,f,allx,xtree,gaia,mask,store):
    import healpy as hp
    name=f['name'];d=REPORT['clusters'][name]
    frozen=load('private_actors_%02d.parquet'%i)
    require(hashlib.sha256('\n'.join(sorted(frozen.physical_id)).encode()).hexdigest()==d['identity_sha'],'actor hash')
    c=f['center'];lim=np.asarray(d['limits']);alpha=d['alpha']
    ar=sectors(mask,c,lim)
    np.testing.assert_allclose(ar.sum(1),np.array(d['area'])[:,1],rtol=1.e-9,atol=1.e-9)
    x=allx.iloc[xtree.query_ball_point(unit(*c),(f['reach']+.03)*np.pi/180)]
    a=load('private_cut_%02d.parquet'%i,columns=[KEY,'ra_deg','dec_deg','r','obs_gi','pointlike','runs','run',
                   'competition','nights','reference_used','status','passes'])
    t=match_audit(a,x,gaia);t['support']=observed(mask,t.ra_deg,t.dec_deg)
    t,chosen,bins=cmd(t,c,lim,alpha)
    np.testing.assert_array_equal(t.physical_id[chosen].values,frozen.physical_id.values)
    np.testing.assert_array_equal(t.common[chosen].values,frozen.common.values)
    np.testing.assert_allclose(bins,d['mode_bins'])
    t['chosen']=chosen
    frozen=frozen.reset_index(drop=True)
    frozen['quad']=np.floor(angle(frozen.ra_deg,frozen.dec_deg,c)*2/np.pi).astype(int)
    frozen['ring8']=hp.ang2pix(8,frozen.ra_deg.to_numpy(),frozen.dec_deg.to_numpy(),lonlat=True)
    profile(t,frozen,f,alpha,store)
    for layer,h in layers(frozen).items():
        g=h.reset_index(drop=True)
        methods=list(zip(ORDER,range(3)))[int(layer=='native'):]
        p=g.on.to_numpy(bool)
        z=grade(g,alpha,d['coverage'])
        data=dict(cluster=name,layer=layer,alpha=alpha,area_on=ar[0].sum(),area_off=ar[1].sum(),
                  coverage_on=d['coverage'][0],coverage_off=d['coverage'][1],**z)
        net=z['net_n']
        for arm,sub in [('on',g[p]),('off',g[~p])]:
            for k,m in {'X':sub.common,'tight':sub.tight,'control10':sub.control10,'rawsame':sub.raw_recovered,
                      'close':sub.neighbour.lt(2),'multi':sub.runs.ge(2),'B':sub.passes.eq(127),
                      'dropstar':(sub.passes.astype(int)&123)==123,'support':sub.status.eq('processed')}.items():
                data[arm+'_'+k]=int(m.sum())
        if layer=='common':require(bool(z['passed'])==d['qualified'],'common gate')
        store['gates'].append(data)
        base={'cluster':name,'layer':layer}
        w=np.where(p,1.,-alpha)
        # A common estimate and its on-only control must not disclose a tiny side mean.
        if p.sum()>=5 and ((~p).sum()>=5 or net<=0):
            store['motion'].append(row_model(g,p.astype(float)/p.sum(),f,base,'target',methods))
        if (~p).sum()>=5:
            store['motion'].append(row_model(g,(~p).astype(float)/(~p).sum(),f,base,'side',methods))
        if net>0 and min(p.sum(),len(g))>=5 and (~p).sum()>0:
            row=row_model(g,w/net,f,base,'net',methods,True)
            if (~p).sum()<5:
                row={k:v for k,v in row.items() if not k.startswith('one_poisson')}
            store['motion'].append(row)
            if layer=='common':
                np.testing.assert_allclose(row['T_norm'],d['common']['subtracted']['norm'][2],atol=1e-8)
        for q in range(4):
            take=g.quad.eq(q)
            store['sector'].append(dict(base,quadrant=q,area_on=ar[0,q],area_off=ar[1,q],
                    n_on=int((take&p).sum()),n_off=int((take&~p).sum())))
        # Keep the published selection fixed. Only the sector area ratio changes.
        ok=np.all(ar>0)
        if ok and p.sum()>=10 and (~p).sum()>=5:
            adjusted=np.where(p,1.,-(ar[0]/ar[1])[g.quad.to_numpy()])
            if adjusted.sum()>0:
                row=row_model(g,adjusted/adjusted.sum(),f,base,'angular',methods)
                row.update(net_n=adjusted.sum(),common_quadrants=int((ar.min(0)>0).sum()))
                store['motion'].append(row)
        idx=g.neighbour.ge(2)&~g.competition
        g0=g.loc[idx].reset_index(drop=True)
        if min(g0.on.sum(),(~g0.on).sum())>=5 and not idx.all():
            u=np.where(g0.on,1.,-alpha)
            if u.sum()>0:
                store['motion'].append(row_model(g0,u/u.sum(),f,base,'isolated',methods))
    print(name,len(frozen),int(frozen.common.sum()),flush=True)


def historical(mask):
    h=load('private_historical_ngc.parquet').reset_index(drop=True)
    p=pd.read_parquet(PS/'v2.16/new/private_cluster.parquet').set_index(KEY).loc[h.physical_id]
    require(h.physical_id.is_unique and len(h)==1606,'historical count')
    for k in ['on','faint','stratum']:
        np.testing.assert_array_equal(p[k],h[k])
    for k in ['cmd_ra','cmd_dec','cmd_color','cmd_R','cmd_mag']:
        h[k]=p[k].to_numpy()
    require(h.cmd_mag.between(18.,23.,inclusive='left').all() and h.cmd_mag.ge(21.).eq(h.faint).all(),'photometry')
    require((h.cmd_R.between(*LIMITS[:2],inclusive='left')==h.on).all() and
            (h.cmd_R.between(*LIMITS[2:],inclusive='left')==~h.on).all(),'geometry')
    assert observed(mask,h.cmd_ra,h.cmd_dec).all()
    np.testing.assert_array_equal([(~h.faint&h.on).sum(),(h.faint&h.on).sum(),(~h.faint&~h.on).sum(),
        (h.faint&~h.on).sum(),(h.common&h.on&~h.faint).sum(),(h.common&h.on&h.faint).sum()],
        [818,700,29,59,191,682])
    h['quad']=np.floor(angle(h.cmd_ra,h.cmd_dec,OLD)*2/np.pi).astype(int)
    ar=area(mask,OLD,LIMITS)
    return h,ar[0,1]/ar[1,1]


def visits(g):
    path=PRIVATE/'ngc_visits.parquet'
    stamp=path.with_suffix('.json')
    if stamp.exists():
        data=read(stamp)
        require(data['hash']==sha(path) and data['parent']==PIN,'bad visit cache')
        z=pd.read_parquet(path)
    else:
        book=Catalogue(PS/'v2.27/release.json')
        hits=[]
        for part,k in g.groupby('partition'):
            d=book.bound(part).parent
            require(sha(d/'read.json')==book.records[part]['input'],'read receipt')
            src=d/'visits.parquet'
            require(sha(src)==read(d/'read.json')['panel'],'visits hash')
            cols=[KEY,'detection_id','group','survey','night','exposure_id']
            for block in pq.ParquetFile(src).iter_batches(columns=cols,batch_size=65536,use_threads=False):
                frame=block.to_pandas(use_threads=False)
                h=frame[frame.physical_id.isin(k.physical_id)]
                if len(h):hits.append(h)
        z=pd.concat(hits,ignore_index=True)
        assert not path.exists()
        z.to_parquet(path,index=False)
        save(stamp,dict(hash=sha(path),parent=PIN))
    assert z.detection_id.is_unique
    ordered=z.groupby(KEY).detection_id.apply(lambda q:hashlib.sha256('\n'.join(q).encode()).hexdigest())
    np.testing.assert_array_equal(ordered.reindex(g.physical_id),g.member_sha)
    return z


def rows_ngc(g,w,name,output):
    if w is None or np.any(np.sum(w!=0,axis=1)<5):return
    y=values(g,CENTER)
    pairs=[]
    mix=np.vstack([w,w[1]-w[0]])
    for pos,(label,u) in enumerate(zip(['bright','faint','difference'],mix)):
        info=prediction(g,u,CENTER)
        a=u@y[:,2]
        np.testing.assert_allclose(a,info['motion'],atol=1.e-9)
        delta=a-(VALUE if pos!=2 else np.zeros(2))
        cov=info['full']+(EXTERNAL if pos!=2 else 0.)
        half=np.sqrt(np.diag(cov))*norm.ppf(1-.05/6)
        r=dict(model=name,arm=label,n_on=int(((u!=0)&g.on).sum()),n_off=int(((u!=0)&~g.on).sum()),
              nonzero_runs=g.loc[u!=0,'run'].nunique(),networks=info['networks'],**wstats(u),
              **v2('T',a),**v2('J',u@y[:,1]),**v2('T_residual',delta),**v2('T_sigma',np.sqrt(np.diag(cov))),
              **v2('lower_joint',delta-half),**v2('upper_joint',delta+half),
              **mat('independent',info['independent']),**mat('shared',info['shared']),**mat('total',cov))
        if g.common.all():r.update(v2('X',u@y[:,0]))
        residual=np.where(g.faint.to_numpy()[:,None],w[1]@y[:,2],w[0]@y[:,2])
        # Exploratory finite-member scatter, not added to the shared 48 draws.
        r.update(mat('member',((y[:,2]-residual)*u[:,None]).T@((y[:,2]-residual)*u[:,None])))
        pairs.append(r)
    # Keep the cross covariance, including both off-diagonal orders.
    cross=np.zeros((2,2))
    for ix in g.groupby('component').indices.values():
        x=g.iloc[ix]
        s=np.array(list(x.response)).reshape(-1,48,4)[:,:,1::2]@tangent(x.ra,x.dec,CENTER).transpose(0,2,1)
        yb,yf=np.einsum('mn,nij->mij',w[:,ix],s)
        cross+=np.cov(np.column_stack([yb,yf]),rowvar=False)[:2,2:]
    pairs[-1].update({'cross_'+j:val for j,val in zip(['EE','EN','NE','NN'],cross.ravel())})
    output.extend(pairs)


def jackknife(g,z):
    ans=[]
    early=z.survey.eq('SDSS')
    u,v=z[early].copy(),z[~early].copy()
    u['scan']=u.group.astype(str).str.rsplit(':',n=1).str[0]
    records=[]
    for group,frame,key in [('SDSS_scan',u,'scan'),('NSC_night',v,'night'),('NSC_frame',v,'exposure_id'),
                            ('quadrant',g,'quad'),('stratum',g,'stratum')]:
        for j,ids in enumerate(frame.groupby(key,sort=True)[KEY].unique()):
            records.append((group,j,g.physical_id.isin(ids).to_numpy()))
    # Mark unidentifiable groups explicitly. Never emit individual deletions for sparse contributors.
    pm=values(g,CENTER)[:,2]
    w0=balance(g,CENTER,[g.stratum])
    sparse={}
    for k,j,mask in records:
        if (mask&g.on).sum()<5:
            sparse[k]=sparse.get(k,0)+1
            continue
        h=g[~mask]
        p=dict(group=k,rank=j,deleted_target=int((mask&g.on).sum()),deleted_side=int((mask&~g.on).sum()),
               bright_share=w0[0,mask].sum(),faint_share=w0[1,mask].sum())
        w=balance(h,CENTER,[h.stratum])
        if w is not None:
            bright,faint=w@pm[~mask]
            p.update(v2('bright',bright));p.update(v2('faint',faint));p.update(v2('difference',faint-bright))
            p.update(remaining_strata=int(h.loc[(w!=0).any(0),'stratum'].nunique()),
                bright_effective=1/(w[0]@w[0]),faint_effective=1/(w[1]@w[1]))
        ans.append(p)
    emit('05_ngc5466_leave',ans)
    return dict(groups=len(records),visits=len(z),omitted_n_lt5=sparse)


def ngc(mask):
    h,alpha=historical(mask)
    v=visits(h)
    data=jackknife(h,v)
    work=[]
    for name,keep in [('matched1',h.on|~h.on),('X',h.common),('B',h.passes.eq(127)),
                      ('multiscan',h.runs.gt(1)),('no_star',(h.passes.astype(int)&123)==123),
                      ('isolated',h.neighbour.ge(2)&~h.competition)]:
        g=h[keep].reset_index(drop=True)
        rows_ngc(g,balance(g,CENTER,[g.stratum]),name,work)
        arm=np.array([~g.faint,g.faint],float)
        for tag,beta in [('target',0.),('area',alpha)]:
            vec=arm*np.where(g.on,1.,-beta)
            if min(vec.sum(1))>0 and (not beta or ((arm@(~g.on).to_numpy())>=5).all()):
                rows_ngc(g,vec/vec.sum(1)[:,None],name+'_'+tag,work)
    z=h[~h.on].reset_index(drop=True)
    zz=np.array([~z.faint,z.faint],float)
    rows_ngc(z,zz/zz.sum(1)[:,None],'side',work)
    # Azimuth-shifted off-cluster windows at the original magnitude and CMD selection.
    for k in range(4):
        side=z[z.quad.isin([k,(k+1)%4])].reset_index(drop=True)
        qq=np.array([~side.faint,side.faint],float)
        if min(qq.sum(1))>=5:
            rows_ngc(side,qq/qq.sum(1)[:,None],'offset_half_'+str(k),work)
    loci=[]
    for (status,q),g in h.groupby(['on','stratum']):
        loci.append(dict(on=int(status),stratum=int(q),n=len(g),bright=int((~g.faint).sum()),
                  faint=int(g.faint.sum()),paired=int(g.common.sum()),B=int(g.passes.eq(127).sum()),
                  runs=g.run.nunique(),near=int(g.neighbour.lt(2).sum())))
    emit('05_ngc5466_support',loci)
    for name,axes in [('colour',[np.floor(h.cmd_color/.25)]),('first_scan',[h.run]),
                      ('cadence',[h.runs,h.nights]),('neighbour',[h.neighbour.lt(2)]),
                      ('colour_scan',[np.floor(h.cmd_color/.25),h.run])]:
        rows_ngc(h,balance(h,CENTER,[h.stratum]+axes),name,work)
    emit('05_ngc5466_models',work)
    data.update(alpha=alpha,area=area(mask,OLD,LIMITS),external=VALUE,external_cov=EXTERNAL,
                center=CENTER,geometry=OLD,limits=LIMITS,baseline_rows=len(h))
    save(PUBLIC/'05_ngc5466_geometry.json',data)


def run():
    t=time.monotonic()
    gaia=gaia_window()
    tree=cKDTree(unit(gaia.a,gaia.d))
    mask,sig=selection_mask(PS)
    require(sig==REPORT['mask'],'opportunity mask')
    x=load('private_x.parquet')
    xhp=cKDTree(x[['xx','xy','xz']].to_numpy())
    z={k:[] for k in ('flow','cmd','gates','sector','counts','motion')}
    for i,f in enumerate(fields()):
        cluster(i,f,x,xhp,tree,mask,z)
    for k in ['native','common','point']:
        require(sum(v['passed'] for v in z['gates'] if v['layer']==k)==ANCHORS[k],k+' count')
    save(PUBLIC/'04_clusters_cmd.json',dict(r_edges=EDGES['r'],colour_edges=EDGES['colour'],rows=z.pop('cmd')))
    for k,rows in z.items():emit('04_clusters_'+k,rows)
    save(PUBLIC/'04_clusters_profile.json',dict(profiles=list(fields()),seed=SEED,draws=NBOOT,anchor=PIN))
    print('cluster readout',time.monotonic()-t,flush=True)
    ngc(mask)
    save(PRIVATE/'groups_run.json',dict(anchor=PIN,parent=sha(SEAL),files=COUNTS))
    print('complete',time.monotonic()-t,flush=True)


def verify():
    rec=read(PRIVATE/'groups_run.json')
    require(rec['parent']==sha(SEAL) and rec['anchor']==PIN,'input mismatch')
    for k,z in rec['files'].items():
        assert sha(PUBLIC/k)==z['sha256']
    def tab(key):return pd.read_csv(PUBLIC/(key+'.csv'))
    def get(r,tag):return np.array([r[tag+'_E'],r[tag+'_N']])
    def covariance(r,key):
        ee,en,nn=(r[key+'_'+q] for q in ('EE','EN','NN'))
        return np.array([[ee,en],[en,nn]])
    def agree(a,b):np.testing.assert_allclose(a,b,atol=1.e-8,rtol=1.e-9)
    gates=tab('04_clusters_gates')
    motion=tab('04_clusters_motion')
    a,common,point=[gates[gates.layer==n] for n in ANCHORS]
    assert common.loc[common.passed==1,'cluster'].to_list()==SIGNAL
    assert (a.n_on.sum(),a.n_off.sum(),common.n_on.sum(),common.n_off.sum())==(11808,2815,3890,2171)
    checked=0
    for i,f in enumerate(fields()):
        x=load('private_actors_%02d.parquet'%i)
        assert x.physical_id.is_unique and x.common.le(x.nearest.le(1.)).all()
        for tag,rows in zip(ANCHORS,[a,common,point]):
            r=rows.iloc[i]
            u=x if tag=='native' else x[x.common]
            if tag=='point':u=u[u.pointlike]
            assert r.cluster==f['name'] and (r.n_on,r.n_off)==(u.on.sum(),u.off.sum())
            alpha=r.area_on/r.area_off
            w=np.where(u.off,-alpha,1.)
            if len(w):
                agree(w.sum()/np.linalg.norm(w),r.Z)
            if not r.passed:continue
            assert r.n_on>=30 and r.n_off>0 and r.Z>4 and min(r.coverage_on,r.coverage_off)>=.5
            d=motion[(motion.cluster==r.cluster)&(motion.layer==tag)&(motion.variant=='net')]
            assert len(d)==1
            m=d.iloc[0]
            w/=w.sum()
            pm,c,s=conditional(u,w,f['center'])
            agree(pm,get(m,'T'))
            agree(pm-np.array(f['gaia']),get(m,'T_bias'))
            agree(c,covariance(m,'T_independent'))
            agree(s,covariance(m,'T_shared'))
            agree(c+s,covariance(m,'T_full'))
            rot=tangent(u.ra_deg,u.dec_deg,f['center'])
            for label,cols in [('J',['pm_e','pm_n']),('X',['xE','xN'])]:
                if label=='X' and tag=='native':continue
                raw=u[cols].to_numpy(dtype=float)
                agree(np.einsum('i,ijk,ik->j',w,rot,raw),get(m,label))
            checked+=1
    assert checked==sum(ANCHORS.values())
    # Independent historical signed-weight estimate and correlated bright/faint difference.
    from v228_cluster import estimate
    h=load('private_historical_ngc.parquet')
    direct=estimate(h,CENTER)['sets']['matched1']
    y=tab('05_ngc5466_models')
    for name,rows in y.groupby('model'):
        assert rows.arm.tolist()==['bright','faint','difference']
        b,f,d=[r for _,r in rows.iterrows()]
        agree(get(f,'T')-get(b,'T'),get(d,'T'))
        cross=np.array([d['cross_'+k] for k in ('EE','EN','NE','NN')]).reshape(2,2)
        agree(covariance(f,'total')+covariance(b,'total')-cross-cross.T-2*EXTERNAL,covariance(d,'total'))
        if name=='matched1':
            agree(rows[['T_E','T_N']].to_numpy(),direct['motion'])
            agree([covariance(r,'total')-(EXTERNAL if j<2 else 0) for j,r in enumerate([b,f,d])],direct['full'])
            np.testing.assert_allclose(d.T_N,1.073,atol=.001)
        elif name=='matched1_area':
            np.testing.assert_allclose(d.T_N,.989,atol=.001)
    summary=dict(issued=PIN,signed_sample='A',counts=ANCHORS,signed_covariances=checked,
                 ngc_effects=y.model.nunique(),native_pair_coverage=[11808,2815,3890,2171],
                 verified=['membership','signed weights','tangent axes','independent noise','network coherence',
                          'bright-faint shared reference cancellation'])
    save(PUBLIC/'04_clusters_check.json',summary)
    print('independent verification',summary,flush=True)


if __name__=='__main__':
    require(__debug__ and os.environ.get('SLURM_JOB_ID'),'compute node required')
    os.umask(0o077)
    import pyarrow as pa
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    if len(sys.argv)==1:run()
    elif sys.argv[1:] == ['verify']:verify()
    else:raise SystemExit('use groups.py [verify]')
