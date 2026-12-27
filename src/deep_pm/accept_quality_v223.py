"""Frozen J only: common QSO, holdout galaxies, calibration and local covariance.
Inputs are physically joined; old matched PM columns serve only for reproducing
the admission mask. The delivery index supplies every measured J state.
"""
from pathlib import Path
import gc
import os
from time import monotonic
import numpy as np
import pandas as pd
from scipy.stats import t
from .io import digest, read_summary, save_json

EDGES=[-np.inf,20,21,22,23,23.5]
MAG=['bright','20','21','22','23']
MODES=('joint_multi_epoch','joint_two_epoch')

def clean(x):
    if isinstance(x,dict): return {str(k):clean(a) for k,a in x.items()}
    if isinstance(x,np.ndarray): return clean(x.tolist())
    if isinstance(x,(list,tuple)): return [clean(a) for a in x]
    if isinstance(x,(np.bool_,np.integer)): return x.item()
    if isinstance(x,(float,np.floating)): return round(float(x),9) if np.isfinite(x) else None
    return x

def wilson(k,n):
    p=k/n; z=1.959963984540054
    a=1+z*z/n; c=(p+z*z/(2*n))/a
    h=z*np.sqrt((p*(1-p)+z*z/(4*n))/n)/a
    return [k,n,p,max(0,c-h),min(1,c+h)]

def fraction(g):
    return wilson(int(np.count_nonzero(g)),len(g))

def scatter(x):
    return 1.4826*np.median(np.abs(x-np.median(x,axis=0)),axis=0)

def numbers(x):
    if len(x)<10:return dict(n=len(x))
    z=np.hypot(*x.T)
    med=np.median(x,axis=0)
    return dict(n=len(x),median=med,mean=x.mean(0),nmad=scatter(x),
                p=np.percentile(z,[50,68,90,95]),c68=np.percentile(np.hypot(*(x-med).T),68),
                tail=[fraction(abs(a)>20) for a in x.T]+[fraction(z>20)])

def errors(v,ve,cen,vn):
    det=ve*vn-cen**2
    ok=np.isfinite(det)&(ve>0)&(vn>0)&(det>0)
    if ok.sum()<10:return dict(n=int(ok.sum()),excluded=int((~ok).sum()))
    e,n=v[ok].T
    u=np.c_[e/np.sqrt(ve[ok]),n/np.sqrt(vn[ok])]
    d=(vn[ok]*e**2+ve[ok]*n**2-2*cen[ok]*e*n)/det[ok]
    return dict(n=len(u),excluded=int((~ok).sum()),median=np.median(u,axis=0),
                nmad=scatter(u),p95=np.percentile(abs(u),95,axis=0),
                axis=[[fraction(abs(a)<=1),fraction(abs(a)<=2),fraction(abs(a)>3)] for a in u.T],
                ellipse=[fraction(d<=-2*np.log1p(-p)) for p in (.68,.95)])

def deleted_quantile(x,codes,counts,q):
    """All exact leave-one-group linear order statistics in two stable sorts."""
    order=np.argsort(x)
    c=codes[order]; n=len(c)
    ranks=np.argsort(c,kind='stable')
    starts=counts.cumsum()-counts
    # Within each group rank minus removed rank = count still present before it.
    base=(n+1)*np.arange(len(counts),dtype=np.int64)
    packed=ranks-np.arange(n)+np.repeat(starts+base,counts)
    def select(target):
        ix=target+np.searchsorted(packed,base+target,side='right')-starts
        return x[order[ix]]
    a=q*(n-counts-1)
    lo=a.astype(np.int64)
    return select(lo)*(1-(a-lo))+select(np.ceil(a).astype(np.int64))*(a-lo)

def bounds(value,replicas):
    r=np.asarray(replicas)
    h=t.ppf(.975,len(r)-1)*np.sqrt(len(r)-1)*r.std(axis=0)
    return np.stack([np.where(h>0,value-h,np.nan),np.where(h>0,value+h,np.nan)])

def jack(x,y,groups):
    """P68 gain percentage, tail difference (fraction), or individual axis medians."""
    z=np.hypot(*x.T)
    if y is None:point=np.median(x,axis=0)
    else:
        w=np.hypot(*y.T)
        point=np.array([100*(1-np.quantile(z,.68)/np.quantile(w,.68)),(z>20).mean()-(w>20).mean()])
    out=dict(value=point);cis=[]
    for name,g in groups.items():
        code,names=pd.factorize(g)
        nk=len(names)
        if nk<5 or np.any(code<0):
            out[name]=dict(groups=nk,missing=int(np.sum(code<0))); continue
        counts=np.bincount(code)
        if y is None:rep=np.column_stack([deleted_quantile(a,code,counts,.5) for a in x.T])
        else:
            tail=(z>20).astype(int)-(w>20)
            rep=np.c_[100*(1-deleted_quantile(z,code,counts,.68)/deleted_quantile(w,code,counts,.68)),
                      (tail.sum()-np.bincount(code,weights=tail))/(len(code)-counts)]
        ci=bounds(point,rep)
        out[name]=dict(groups=nk,effective=len(x)**2/np.square(counts.astype(float)).sum(),ci=ci)
        cis.append(ci)
    if len(cis)==3:
        out['envelope']=[np.min(cis,axis=0)[0],np.max(cis,axis=0)[1]]
    return out

def groupkeys(g):
    return {k:g[k].to_numpy() for k in ('sky16','run','night')}

def state(g):
    return g[['pm_e','pm_n']].to_numpy(dtype=float)

def diag(g,ci=False):
    if len(g)<10:return dict(n=len(g))
    x=state(g)
    r=numbers(x)
    r['E0']=errors(x,*[g[k].to_numpy(dtype=float) for k in ('ve','cen','vn')])
    if ci:r['axis_ci']=jack(x,None,groupkeys(g))
    return r

def paired(g,ref,ci=True):
    if len(g)<10:return dict(n=len(g))
    x=state(g); y=g[[ref+'_pm_e',ref+'_pm_n']].to_numpy(dtype=float)
    assert np.isfinite(y).all()
    a=numbers(x); b=numbers(y)
    r=dict(n=len(g),J=a,external=b,gain=100*(1-a['p'][1]/b['p'][1]),delta=numbers(x-y))
    if ci:r['paired']=jack(x,y,groupkeys(g))
    return r

def contrasts(f):
    out=[]
    for mode in MODES:
        a=f.loc[f['mode'].eq(mode)]
        for ref in ['xiao','nsc','third']:
            ids=a[['xiao_pm_e','xiao_pm_n']].notna().all(axis=1)&a.scan_zone.eq(3)
            nsc=a[['nsc_pm_e','nsc_pm_n']].notna().all(axis=1)
            select={'xiao':ids,'nsc':nsc,'third':ids&nsc}[ref]
            g=a.loc[select]
            for i,lo in enumerate(MAG):
                b=g.loc[g.bin_r.eq(i)]
                v=dict(mode=mode,ref=ref,mag=lo,n=len(b))
                if ref=='third':
                    for cmp in ['xiao','nsc']:v[cmp]=paired(b,cmp,False)
                else:
                    v['raw']=paired(b,ref,lo in MAG[2:])
                    if mode==MODES[1]:
                        keep=b.passes.eq(127).fillna(False)
                        v['matched_cuts']=paired(b.loc[keep],ref,lo in MAG[2:])
                    if mode==MODES[0]:
                        keep=b.high_quality.fillna(False)
                        v['hq']=paired(b.loc[keep],ref,lo in MAG[2:])
                        v['lost']=paired(b.loc[~keep],ref,False)
                out.append(v)
    return out

def matched(f):
    """Shared coarse strata, pair IDs independently of proper motion."""
    out={}
    m=f.loc[f.xiao_pm_e.notna()&f.xiao_pm_n.notna()&f.scan_zone.eq(3)&
            f.bin_r.between(2,4)&f.obs_gi.between(-1,4)&f.competition.notna()]
    s=m.assign(col=np.floor(m.obs_gi*2),time=np.floor(m.span_years/3),fine=np.floor(m.r*2))
    by=['sky16','fine','time','competition','col']
    s=s.sort_values('draw')
    s['serial']=s.groupby(by+['mode'],observed=True).cumcount()
    t=s[s.duplicated(by+['serial'],keep=False)]
    for i,lo in enumerate(MAG[2:],2):
        r=t[t.bin_r.eq(i)]
        out[lo]={k:paired(r[r['mode'].eq(k)],'xiao',False) for k in MODES}
        assert out[lo][MODES[0]]['n']==out[lo][MODES[1]]['n']
    return out


def district(f,axis):
    z=f.groupby(axis,observed=True)
    return {str(k):diag(g) for k,g in z if len(g)>=30}

def split_features(f):
    n=len(f)
    if n<10:return dict(n=n)
    # Density is a label on the observed control set, never survey completeness.
    freq=f.groupby('sky32').draw.transform('size')
    return f.assign(scan=np.where(f.sdss_runs.eq(1),'one','repeat'),
        nights=pd.cut(f.nsc_nights,[-1,1,3,8,20,np.inf]),
        colour=pd.cut(f.obs_gi,[-1,0,.5,1,1.5,2,3,4],right=False),
        span=pd.cut(f.span_years,[0,5,10,15,20,30,np.inf],right=False),
        density=pd.cut(freq,[0,10,30,100,300,1000,np.inf]),
        sec=pd.cut(f.secz,[1,1.1,1.3,1.5,2,5],right=False),
        leverage=pd.cut(f.maximum_group_leverage,[-1,.5,.75,.95,1.001]),
        times=pd.cut(f.nfit,[0,4,10,25,100,np.inf]),
        in_core=f.k.fillna(0).gt(0))

def skyrows(g):
    """RING NSIDE 32. Per-pixel uncertainty is iid descriptive only."""
    k=g.groupby('sky32')
    v=k[['pm_e','pm_n']].median()
    residual=abs(g[['pm_e','pm_n']]-k[['pm_e','pm_n']].transform('median'))
    w=1.4826*residual.groupby(g.sky32).median()
    c=k.size()
    a=np.column_stack([v.index,c,v,w,1.2533*w.values/np.sqrt(c.values[:,None])])
    return a[a[:,1]>=10]

def layered(f,lab):
    out={}
    for i,lo in enumerate(MAG):
        s=f[f.bin_r==i]
        if len(s)<10:out[lo]=dict(n=len(s));continue
        # Keep both means with/without the fixed recommended selection.
        base=diag(s,ci=lo in ['21','22','23'])
        base['layers']={k:diag(s[s[k].fillna(False)]) for k in ['loose','high_quality']}
        if lo in ['21','22','23']:
            h=split_features(s)
            base['by']={k:district(h,k) for k in ('scan','component','span','density','competition',
                       'nights','colour','pointlike','sec','in_core','cam','dominant_survey','edge','leverage','times') if k in h}
            # Median of matched early scan, PM support and geometry strata.
            ok=h[h.colour.notna()&h.span.notna()&h.competition.notna()].copy()
            by=['sky16','scan','span','competition']
            ctrl=ok.groupby(by,observed=True)
            eligible=(ctrl.draw.transform('size')>=20)&(ctrl.colour.transform('nunique')>1)
            for ax in ['pm_e','pm_n']:
                ok[ax]=ok[ax]-ctrl[ax].transform('median')
            center=ok.loc[eligible].groupby('colour',observed=True)[['pm_e','pm_n']]
            base['colour_centred']={str(t):numbers(y.to_numpy()) for t,y in center if len(y)>=30}
        if lo in ['21','22']:base['pixels']=skyrows(s)
        out[lo]=base
    return out

def mean_stats(a,z):
    # Resampling independent sky blocks, keeping both components and both halves paired.
    v=np.c_[a,np.sum(a*a,axis=1)]
    m=v.mean(0)
    q=np.array([m[0],m[1],np.sqrt(m[2])])
    codes,ids=pd.factorize(z)
    r=dict(point=q,n=len(ids))
    if len(ids)>=5:
        counts=np.bincount(codes)
        draw=(v.sum(0)-np.column_stack([np.bincount(codes,weights=t) for t in v.T]))/(len(z)-counts[:,None])
        draw[:,2]=np.sqrt(np.maximum(draw[:,2],0))
        r.update(ci=bounds(q,draw))
    return r

def fields(f,spans=((.10,256),(.21,128),(.50,32),(1.,16),(2.,8))):
    """Disjoint caps within RING cells. Split fields by a fixed identity order."""
    import healpy as hp
    columns=['ra_deg','dec_deg','pm_e','pm_n','draw','ind_e','ind_n','ve','vn','run','night','dominant_group']
    a=f.loc[f.bin_r.isin([2,3]),columns].reset_index(drop=True)
    if len(a)<10:return dict(n=len(a))
    rar=a.ra_deg.to_numpy();dec=a.dec_deg.to_numpy()
    vectors=np.asarray(hp.ang2vec(rar,dec,lonlat=True)).reshape(-1,3)
    x=state(a)
    ids=a.draw.to_numpy()
    iv=a[['ind_e','ind_n']].to_numpy()
    tv=a[['ve','vn']].to_numpy()
    out=dict(n=len(a),scales=[])
    for deg,nside in spans:
        pix=hp.ang2pix(nside,rar,dec,lonlat=True)
        radial=np.einsum('ij,ji->i',vectors,np.array(hp.pix2vec(nside,pix)))
        keep=np.flatnonzero(radial>=np.cos(np.radians(deg)))
        order=keep[np.lexsort((ids[keep],pix[keep]))]
        cells,offset,counts=np.unique(pix[order],return_index=True,return_counts=True)
        d=dict(radius=deg,nside=nside,n=len(keep),cells=len(cells),
               empty_all_sky=12*nside*nside-len(cells),sample={})
        for n in (5,10,20,40):
            k=counts>=n
            b=dict(fields=int(k.sum()),sparse=int((~k).sum()),eligible=int(counts[k].sum()))
            d['sample'][n]=b
            if k.sum()<5:continue
            pc=cells[k];sub=order[offset[k,None]+np.arange(n)]
            ra,dc=hp.pix2ang(nside,pc,lonlat=True)
            block=hp.ang2pix(8,ra,dc,lonlat=True)
            v=x[sub];both=v.mean(1)
            v1=v[:,:n//2].mean(1);v2=v[:,n//2:].mean(1)
            diff=(v1-v2)*np.sqrt((n//2)*(n-n//2))/n
            b.update(whole=mean_stats(both,block),half=mean_stats(diff,block),
                     rms_center=np.linalg.norm(both.std(0)),
                     half_product=(v1*v2).mean(0),independent=np.sqrt(iv[sub].sum(1).mean(0))/n,
                     naive_E0=np.sqrt(tv[sub].sum(1).mean(0))/n)
            # One disjoint random pair per field for each adjacent pair, speed independent.
            p=sub[:,0:n-1:2].reshape(-1); q=sub[:,1:n:2].reshape(-1)
            separation=np.rad2deg(np.arccos(np.clip((vectors[p]*vectors[q]).sum(1),-1,1)))
            ac=x[p]*x[q]
            centered=(x[p]-both.mean(0))*(x[q]-both.mean(0))
            b['pairs']=dict(n=len(p),fraction=n//2/(n*(n-1)/2),degrees=np.percentile(separation,[16,50,84]),
                             raw=ac.mean(0),centered=centered.mean(0),sharing={})
            for g in ('run','night','dominant_group'):
                aa=a[g].to_numpy()[p];bb=a[g].to_numpy()[q]
                valid=pd.notna(aa)&pd.notna(bb)
                if valid.sum():b['pairs']['sharing'][g]=fraction(aa[valid]==bb[valid])
            # Per-axis autocorrelation intervals from disjoint sky-block deletion.
            b['pairs']['block']=mean_stats(ac.reshape(-1,n//2,2).mean(1),block)
            b['split_joint']=mean_stats(v1*v2,block)
        out['scales'].append(d)
    return out

def hists(g):
    results={}
    for name,xe in [('r',np.arange(16,23.51,.1)),('obs_gi',np.arange(-1,4.01,.1))]:
        u=g[name].to_numpy(); y=state(g)
        edges=np.linspace(-40,40,101)
        trends=[]
        for l,h in zip(xe[::4],xe[4::4]):
            v=y[(u>=l)&(u<h)]
            if len(v)>=30:trends.append([(h+l)/2,len(v),*np.median(v,axis=0),*scatter(v)])
        results[name]=dict(density=[np.histogram2d(u,ax,[xe,edges])[0].astype(int) for ax in y.T],x=xe,y=edges,trend=trends)
    return results


def ticket(b):
    """Bind old admission, historical roles and signed J to this exact output."""
    from hashlib import sha256
    ix=sorted((b/'v2.23/index').glob('*.parquet'))
    assert len(ix)==33
    proof=read_summary(b/'v2.23/receipts/index.json')
    assert len(proof['parts'])==33
    for p,ticket0 in zip(ix,proof['parts']):
        assert p.stat().st_size==ticket0["bytes"]
        assert not ticket0["n"][3] and read_summary(p.with_suffix('.json'))==ticket0
    files={'spectra':('v2.9/adopted/v2.8/adoption/science/private_spectra.parquet','v2.11/pairs.json','spectra'),
           'training':('v2.9/private_pilot.parquet','v2.9/pilot.json','sha'),
           'identities':('v2.12/private_result.parquet','v2.12/paired.json','sha'),
           'geometry':('v2.12/private_confirm.parquet','v2.12/confirmation.json','sha')}
    checks={k:digest(b/p) for k,(p,r,s) in files.items()}
    for k,(_,r,s) in files.items():assert checks[k]==read_summary(b/r)[s],k
    checks['index_signature']=digest(b/'v2.23/receipts/index.json')
    checks['master']=digest(b/'v2.12/release.json')
    assert checks['master']=='83bcffaa47fc3a3d709cdef079d667d6f3b52e6932fe8413bec2f8b23810758b'
    checks['index_stat']=sha256(str([(p.name,p.stat().st_size,p.stat().st_mtime_ns) for p in ix]).encode()).hexdigest()
    from inspect import getsource
    checks['projection']=sha256(getsource(project).encode()).hexdigest()
    return ix,{k:str(b/p) for k,(p,_,_) in files.items()},checks

def project(db,ix,paths,out):
    """One indexed join for all roles. The signed upstream PM is only an eligibility filter."""
    db.read_parquet([str(a) for a in ix]).create_view('ix')
    for key,path in paths.items():db.read_parquet(path).create_view(key)
    db.execute("""create temp table admission as
        select external as physical_id, q, r as historical_r, mode as historical_mode, reference_r as spec_r,
               xiao_pm_e,xiao_pm_n,nsc_pm_e,nsc_pm_n
        from spectra where valid and isfinite(pm_e+pm_n)""")
    a=db.sql("select count(*),count(distinct physical_id),count(distinct q) from admission").fetchone()
    assert a[0]==a[1]==a[2]
    # Identical to final_model_v211.colour + chromatic_model_v29.regress.
    db.execute("""create temp table tr as
       with t as (select * from training where role='train' and not night_test and not cell_test),
       g as (select physical_id,sum(var_gi)*if(count(*)>2,pi()/2,1)/(count(*)::double**2) as p22
             from t where isfinite(var_ri) and isfinite(var_gi) and isfinite(cov_ri_gi) group by 1)
       select distinct t.physical_id from t join g using (physical_id)
       where t.supported and g.p22 between 0 and .25 and t.kind in ('APO/r','DECam/g','DECam/r','DECam/z')""")
    db.execute("""create temp table val as
       select physical_id,primary_instrument as main_cam,geom.secz
       from identities left join (select physical_id, median(sec_z) as secz from geometry
       where sec_z between 1 and 5 and kind in ('DECam/g','DECam/r','DECam/z') group by 1) geom using(physical_id)""")
    roles=db.sql("""select (select count(*) from tr),(select count(*) from val),
                          (select count(*) from tr inner join val using (physical_id))""").fetchone()
    assert not roles[2]
    db.execute("""create temp table labels as
        select a.* exclude(q),tr.physical_id is not null as trained,
               val.physical_id is not null as confirmed,main_cam,secz
        from admission a left join tr using(physical_id) left join val using(physical_id)""")
    fields=set(db.table('ix').columns)
    cam="i.cam" if 'cam' in fields else 'l.main_cam'
    # Persist pseudorandom sort order privately. Original key retained for audit.
    db.execute(f"""copy (
       select i.physical_id,hash(i.physical_id,223) as draw, i.mode,i.scan_zone,i.r,
              i.ra_deg,i.dec_deg,i.pm_e,i.pm_n,i.ve,i.cen,i.vn,i.ind_e,i.ind_n,
              i.sdss_runs,i.nsc_nights,i.span_years,i.run,i.night,i.dominant_group,
              i.pointlike,i.high_quality,i.loose,i.competition,i.k,i.held,i.obs_gi,i.component,
              i.edge,i.maximum_group_leverage,i.nfit,i.passes,
              (i.holdout_reference and not i.reference_used and i.reference_count=1) as check_held,
              l.physical_id is not null as spec,l.* exclude (physical_id,main_cam),{cam} as cam
       from ix i left join labels l using (physical_id)
       where i.status='finite' and i.mode in ('joint_multi_epoch','joint_two_epoch')
             and i.scan_zone in (1,3)
             and (l.physical_id is not null or (i.held and i.scan_zone=3)))
       to '{out}' (format parquet,compression zstd)""")
    feature=dict(spectra=a[0],train=roles[0],confirm=roles[1],overlap=roles[2])
    return feature

def read_panel(db,out,cond):
    import healpy as hp
    g=db.sql(f"""select * exclude(physical_id) from read_parquet('{out}') where {cond}""").df()
    assert g.draw.is_unique
    assert g.held.fillna(False).eq(g.check_held.fillna(False)).all()
    for col in ('run','night','dominant_group','cam','mode','historical_mode'):
        if col in g:g[col]=g[col].astype('category')
    assert not g.pm_e.isna().any() and not g.pm_n.isna().any()
    g['sky16']=hp.ang2pix(16,g.ra_deg.to_numpy(),g.dec_deg.to_numpy(),lonlat=True)
    g['sky32']=hp.ang2pix(32,g.ra_deg.to_numpy(),g.dec_deg.to_numpy(),lonlat=True)
    g['bin_r']=np.searchsorted(EDGES,g.r.to_numpy(),side='right')-1
    g['dominant_survey']=g.dominant_group.str.split(':',n=1).str[0].astype('category')
    g=g.sort_values('draw',ignore_index=True)
    return g

def compatible(b,panels):
    check=[]
    history=read_summary(b/'v2.12/pairs.json')['rows']
    for row in panels:
        if not row['mag'].isdigit() or row['ref']=='third':continue
        hist=next((x for x in history if x['mode']==row['mode'] and x['comparison']==row['ref'] and x['mag']==int(row['mag'])),None)
        if hist is None:continue
        a=row['raw'];diff=[]
        for old,new in [('ours','J'),('external','external')]:
            v=hist[old]
            diff.append([a['n']-v['n'],a[new]['p'][1]-v['radial_p68'] if a['n']>=10 and 'radial_p68' in v else None])
        check.append(dict(mag=row['mag'],ref=row['ref'],mode=row['mode'],J=diff[0],external=diff[1]))
    return check

def process_qso(b,g):
    assert (g.historical_mode==g['mode']).all()
    magdiff=np.nanmax(np.abs(g.r-g.historical_r))
    np.testing.assert_allclose(g.r,g.historical_r,equal_nan=True)
    out=dict(n=len(g),max_r_delta=magdiff,train=int(g.trained.sum()),confirm=int(g.confirmed.sum()),
             both_held_spec=int(g.held.sum()),missing_project_r=int(g.r.isna().sum()),
             r_spec_not_project=int((abs(g.spec_r-g.r)>.1).sum()))
    print('QSO historical',out,flush=True)
    out['comparisons']=contrasts(g)
    out['closure']=compatible(b,out['comparisons'])
    out['matched']=matched(g)
    print('paired comparisons',out['closure'],flush=True)
    base=g[g.scan_zone.eq(3)&g['mode'].eq(MODES[0])]
    out['all']=layered(base,'all')
    out['training']=dict((label,diag(base[base.trained&base.bin_r.eq(i)])) for i,label in enumerate(MAG))
    independent=base[base.confirmed & ~base.trained]
    out['confirm_multi']=len(independent)
    out['confirmations']=layered(independent,'confirmation')
    out['fields']=fields(independent)
    out['hist']=hists(independent)
    out['leakage']=dict()
    for name,subset in [('all',base),('r21_23',base[base.bin_r.between(2,3)])]:
        out['leakage'][name]=dict(n=len(subset),loose=fraction(subset.loose.fillna(False)),
                               accepted=fraction(subset.high_quality.fillna(False)))
    return out

def process_held(g):
    out=dict(n=len(g),qso_overlap=int(g.spec.sum()),missing_project_r=int(g.r.isna().sum()),by_mode=g['mode'].value_counts().to_dict())
    print('held sample',out,flush=True)
    base=g.loc[g['mode'].eq(MODES[0]) & ~g.spec]
    small=base.loc[base.bin_r.between(2,4)]
    out['all']=layered(base,'held')
    print('galaxy strata finished',len(small),flush=True)
    out['fields']=fields(base)
    return out

def run(b):
    import duckdb
    t0=monotonic()
    d=b/'v2.23'
    ix,paths,signature=ticket(b)
    raw=d/'private_quality_frozen.parquet'
    done=d/'quality_join.json'
    with duckdb.connect() as db:
        db.execute("set threads=20;set memory_limit='31GB';set preserve_insertion_order=false;set max_temp_directory_size='60GB'")
        db.execute('set temp_directory=?',[os.environ['TMPDIR']])
        if not done.exists():
            a=project(db,ix,paths,raw.with_suffix('.part'))
            raw.with_suffix('.part').replace(raw)
            save_json(done,dict(inputs=signature,sha=digest(raw),scope=a))
        rec=read_summary(done)
        assert rec['inputs']==signature and rec['sha']==digest(raw)
    print('elapsed join',monotonic()-t0,flush=True)
    for tag,select,func in [('qso','spec',lambda x:process_qso(b,x)),('held','held',process_held)]:
        target=d/('quality_'+tag+'.json')
        if target.exists():
            assert read_summary(target)['inputs']==signature and read_summary(target)['code']==digest(Path(__file__))
            continue
        with duckdb.connect() as db:
            db.execute("set threads=12;set memory_limit='18GB'")
            sample=read_panel(db,raw,select)
        result=func(sample)
        save_json(target,clean(dict(inputs=signature,code=digest(Path(__file__)),data=result)))
        print(tag,len(sample),monotonic()-t0,flush=True)
        del sample,result
        gc.collect()

if __name__=='__main__':
    assert os.environ.get('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')

