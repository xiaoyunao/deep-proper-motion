"""NGC 5466 by optical CMD only. No member is chosen by its motion."""
from pathlib import Path
import numpy as np
import pandas as pd
import json

CENTER=(211.3637,28.5344)
TARGET=(.075,.210)
BACKGROUND=(.400,float(np.sqrt(.4**2+.210**2-.075**2)))
def _phot(B):
    p=Path(B)/'v2.0/ngc_photometry/private_photometric_parent.csv.gz'
    if not p.exists():
        p=next((Path(B)/'v2.0').glob('*/private_photometric_parent.csv.gz'))
    t=pd.read_csv(p,usecols=['ra','dec','r0','color','radius','cmd_v20'])
    return t,p

def _regions(B):
    """Only geometry, photometry and coverage; does not read any target PM."""
    B=Path(B)
    reg=json.loads((B/'v2.4/joint/registration/private_full_coordinate_plan.json').read_text())['cores']
    fields={'ngc5466':CENTER,'ngc5272':(205.55,28.38),'ngc5904':(229.64,2.08)}
    for p in (B/'v2.3').glob('*/private_HST_geometric_registration.json'):
        fields.update({r['field']:r['center_deg'] for r in json.loads(p.read_text())['selected']})
    out={'centres':fields,'opportunities':{}}
    for field,(a,d) in fields.items():
        names=[]
        for e in reg:
            l,h=e['spec']['ra']
            s,n=e['spec']['dec']
            if (a-l+.54)%360 < h-l+1.08 and s-.48<d<n+.48:
                if (B/'v2.12/production/delta'/(e['core']+'.parquet')).exists():
                    names.append(e['core'])
        out['opportunities'][field]=names
    out['cores']=out['opportunities']['ngc5466']
    try:
        t,p=_phot(B)
        out['cmd']={name:[int((t.cmd_v20&t.radius.between(lo,hi,inclusive='left')&t.r0.between(m,m+.5,inclusive='left')).sum())
                for m in np.arange(18,23,.5)] for name,(lo,hi) in [('on',TARGET),('off',BACKGROUND)]}
    except (StopIteration,FileNotFoundError,ValueError) as exc:out['error']=str(exc)
    return out

from functools import lru_cache
from scipy.spatial import cKDTree
from .io import digest

REF=np.array([-5.336,-.809])  # v2.0 frozen external cluster reference
AREA=np.array([.11789105027447147,.11441458639074605])
RATIO=AREA[0]/AREA[1]
CMD_SHA='6726d18cdfe6eb0d13ff3d47bf3b8a4d7c3f1c498ff7b27f41af8a6e3953a3f4'

def unit(ra,dec):
    a,d=np.deg2rad(ra),np.deg2rad(dec)
    return np.c_[np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)]

def reciprocal(a,b):
    if len(a)<2 or len(b)<2:
        return np.empty(0,int),np.empty(0,int)
    d,j=cKDTree(b).query(a,k=2)
    e,i=cKDTree(a).query(b,k=2)
    u=j[:,0]
    arc=np.deg2rad(1/3600)
    x=np.flatnonzero((d[:,0]<.45*arc)&(d[:,1]>arc)&(i[u,0]==np.arange(len(a)))&(e[u,1]>arc))
    return x,u[x]

@lru_cache(maxsize=1)
def frozen(B):
    B=Path(B)
    p,pth=_phot(B)
    assert digest(pth.parent/'sample_registration.json')==CMD_SHA
    cores=_regions(B)['cores']
    tables=[]
    for n in cores:
        path=B/'v2.12/production/delta'/(n+'.parquet')
        assert digest(path)==json.loads(path.with_suffix('.json').read_text())['sha']
        t=pd.read_parquet(path,columns=['physical_id','ra_deg','dec_deg'])
        t=t[(abs(t.ra_deg-CENTER[0])<.6)&(abs(t.dec_deg-CENTER[1])<.5)]
        tables.append(t.assign(cluster_core=n))
    t=pd.concat(tables,ignore_index=True)
    assert t.physical_id.is_unique
    ii,jj=reciprocal(unit(p.ra,p.dec),unit(t.ra_deg,t.dec_deg))
    g=p.iloc[ii].reset_index(drop=True).copy()
    g[['physical_id','cluster_core']]=t.iloc[jj][['physical_id','cluster_core']].reset_index(drop=True)
    g['on']=g.radius.between(*TARGET,inclusive='left')
    off=g.radius.between(*BACKGROUND,inclusive='left')
    g=g[g.cmd_v20&g.r0.between(18.,23.,inclusive='left')&(g.on|off)].copy()
    g['faint']=g.r0.ge(21)
    g['sector']=(g.ra>CENTER[0]).astype(int)+2*(g.dec>CENTER[1]).astype(int)
    g['stratum']=g.sector+4*g.radius.ge(.145).astype(int)
    return g.rename(columns={'ra':'cmd_ra','dec':'cmd_dec','radius':'cmd_R','color':'cmd_color','r0':'cmd_mag'})

def members(B,n):
    a=frozen(Path(B))
    return a[a.cluster_core.eq(n)].copy()


def _arrays(t,m):
    y=t[[m+'e',m+'n']].to_numpy(float)
    v=np.stack(t[m+'cov']).astype(float).reshape(len(t),2,2)
    d=np.stack(t[m+'draw']).astype(float).reshape(len(t),48,2)
    d-=d.mean(1,keepdims=True)
    independent=v-np.einsum('nki,nkj->nij',d,d)/47
    assert np.isfinite(y).all() and np.isfinite(independent).all()
    if np.linalg.eigvalsh(independent).min() < -1.e-6:
        raise ValueError('shared covariance exceeds total: check draw and covariance units/order')
    return y,independent,d

def moment(a,w):
    """w already normalized, supports signed contrasts including background subtraction."""
    y,v,d=a
    independent=np.einsum('n,nij->ij',w*w,v)
    shared=np.einsum('n,nki->ki',w,d)
    common=shared.T@shared/47
    mean=w@y
    cov=common+independent
    # Draw-count sensitivity, conditional on the adopted perturbation scheme.
    rng=np.random.default_rng(216)
    b=shared[rng.integers(48,size=(500,48))]
    floor=np.sqrt(b.var(axis=1,ddof=1).sum(axis=1))
    return dict(mean=mean,independent=independent,common=common,cov=cov,
                common_mc95=np.percentile(floor,[2.5,97.5]),
                norm=float(np.linalg.norm(mean)),noise_adjusted_sq=mean@mean-np.trace(cov))

def _boot(group,y,bright,faint):
    """Resample physical groups jointly for both realisations. Report crossings of zero."""
    i,names=pd.factorize(group)
    n=len(names)
    if n<2:return {'groups':n}
    rng=np.random.default_rng(5466216)
    z=[]
    count=rng.multinomial(n,np.full(n,1./n),size=1000)
    for w in (bright,faint):
        den=count@np.bincount(i,weights=w,minlength=n)
        a=np.zeros((n,y.shape[1],2))
        np.add.at(a,i,w[:,None,None]*y)
        with np.errstate(divide='ignore',invalid='ignore'):
            positive=np.where(den>0,den,np.nan)
            z.append(np.einsum('ig,gjk->ijk',count,a)/positive[:,None,None])
    diff=z[1]-z[0]
    diff=diff[np.isfinite(diff).all((1,2))]
    if len(diff)<100:return dict(groups=n,valid=len(diff))
    norm=np.linalg.norm(diff,axis=2)
    return dict(groups=n,valid=len(diff),ci=np.percentile(diff,[2.5,97.5],axis=0),
                norm_change=np.percentile(norm-norm[:,[0]],[2.5,97.5],axis=0))

def means(t,modes):
    if len(t)<10:return dict(n=len(t))
    a={m:_arrays(t,m) for m in modes}
    w=np.ones(len(t))/len(t)
    out={m:moment(a[m],w) for m in modes}
    for m in modes:
        out[m]['external_difference']=out[m]['mean']-REF
        out[m]['median']=np.median(a[m][0],axis=0)
    return dict(n=len(t),groups={c:int(t[c].nunique()) for c in ('early','late','origin')},**out)

def contrasts(t,modes,method):
    """Faint minus bright. Controls retain effective on/off area ratio."""
    if method!='background':t=t[t.on]
    t=t.reset_index(drop=True)
    total=t.groupby(['on','faint']).size()
    if min(total.get((True,q),0) for q in (False,True))<10:return {}
    h=t.faint.to_numpy()
    w=np.ones(len(t))
    if method=='matched':
        n=t.groupby(['stratum','faint']).size().unstack(fill_value=0)
        w=t.stratum.map(n.min(axis=1)).to_numpy()/t.groupby(['stratum','faint']).stratum.transform('size').to_numpy()
    if method=='background':
        if min(total.get((False,q),0) for q in (False,True))<5:return {}
        w[~t.on.to_numpy()]=-RATIO
    u,v=w*(~h),w*h
    if min(u.sum(),v.sum())<5:return {}
    u=u/u.sum()
    v=v/v.sum()
    arrays={m:_arrays(t,m) for m in modes}
    y=np.stack([arrays[m][0] for m in modes],axis=1)
    out=dict(modes=modes,neff=[1/(u@u),1/(v@v)])
    for m in modes:
        x=arrays[m]
        out[m]=dict(bright=moment(x,u),faint=moment(x,v),delta=moment(x,v-u))
        out[m]['norm_change']=out[m]['delta']['norm']-out[modes[0]]['delta']['norm']
    for key in ['sid','origin','early','late','stratum']:
        if key=='stratum' and method=='background':continue
        out[key]=_boot(t[key].astype(str),y,u,v)
    return out

def growth(t,modes):
    """Compare means of disjoint, balanced samples against forecasts. No clipping."""
    rng=np.random.default_rng(5466216)
    rows=[]
    for faint in [False,True]:
        for radius in [.11,.145,.18,.21]:
            u=t[t.on&(t.faint==faint)&t.cmd_R.lt(radius)]
            if len(u)<20:continue
            a={m:_arrays(u,m) for m in modes}
            sector=u.sector.to_numpy()
            for n in (5,10,20,40,80,160,320):
                if len(u)<2*n:continue
                by={m:[] for m in modes}
                for _ in range(100):
                    # Random order within each sector, adjacent pairs assigned to disjoint halves.
                    order=np.lexsort((rng.random(len(u)),sector))
                    ix=rng.choice(len(order)//2,n,replace=False)
                    i,j=order[2*ix],order[2*ix+1]
                    flip=rng.random(n)<.5
                    i,j=np.where(flip,j,i),np.where(flip,i,j)
                    for m in modes:
                        y,v,d=a[m]
                        d1,d2=d[i].mean(0),d[j].mean(0)
                        ci=np.trace((v[i]+v[j]).sum(0))/(2*n*n)
                        cc=((d1*d1+d2*d2).sum())/94
                        cp=((d1-d2)**2).sum()/94
                        empirical=np.sum((y[i].mean(0)-y[j].mean(0))**2)/2
                        by[m].append([ci,cc,ci+cc,ci+cp,empirical])
                row=dict(n=n,faint=faint,radius=radius,available=len(u))
                for m in modes:
                    b=np.asarray(by[m])
                    row[m]=dict(radial_rms=np.sqrt(np.maximum(0,b.mean(0))),
                         common_scatter=np.sqrt(np.percentile(b[:,1],[16,84])))
                rows.append(row)
    return rows


def _qso(t,modes,ref_span):
    """Zero-motion comparison at the same angular scales within disjoint origin cohorts."""
    if t.empty:return {}
    t=t.copy()
    if np.isfinite(ref_span) and 'span' in t:t=t[abs(t.span-ref_span)<=4]
    out={}
    for band in [21,22]:
        r=t[t.r.between(band,band+1,inclusive='left')].copy()
        if not len(r):continue
        for radius in [.145,.21]:
            groups=[]
            for _,z in r.groupby('origin'):
                pos=unit(z.ra,z.dec)
                center=np.median(pos,axis=0)
                sub=z[np.linalg.norm(pos-center/np.linalg.norm(center),axis=1)<2*np.sin(np.deg2rad(radius)/2)]
                if len(sub)>=5:groups.append(sub)
            if not groups:continue
            for n in [5,10,20,40]:
                stats=[]
                for z in groups:
                    if len(z)<n:continue
                    g=z.iloc[np.random.default_rng(216).permutation(len(z))[:n]]
                    stats.append([moment(_arrays(g,m),np.full(n,1./n)) for m in modes])
                if len(stats)<3:continue
                z=dict(n=n,radius=radius,band=band,fields=len(stats))
                for i,m in enumerate(modes):
                    a=[h[i] for h in stats]
                    mu=np.stack([b['mean'] for b in a])
                    cov=np.stack([b['cov'] for b in a])
                    vi=np.stack([b['independent'] for b in a])
                    z[m]=dict(rms=np.sqrt(np.mean((mu*mu).sum(1))),bias=mu.mean(0),
                            prediction=np.sqrt(np.mean(np.trace(cov,axis1=1,axis2=2))),
                            unshared=np.sqrt(np.mean(np.trace(vi,axis1=1,axis2=2))),
                            coverage=np.mean(abs(mu)<=np.sqrt(cov.diagonal(axis1=1,axis2=2)),axis=0))
                out['%s_%.3f_%s'%(band,radius,n)]=z
    return out

def phot_counts():
    from .stellar_inventory_v213 import B
    t,path=_phot(B)
    tr=pd.read_csv(path,usecols=['mw_transmission_g','mw_transmission_r'])
    t['reddening']=-2.5*np.log10(tr.mw_transmission_g/tr.mw_transmission_r)
    edges=np.arange(18.,23.01,.5)
    cols=np.linspace(-.2,1.4,65)
    mag=np.linspace(18.,23.,61)
    result=dict(bins=edges,x=cols,y=mag,areas=AREA,registration=digest(path.parent/'sample_registration.json'),
                photometry=digest(path))
    for name,(lo,hi) in [('target',TARGET),('field',BACKGROUND)]:
        u=t[t.radius.between(lo,hi,inclusive='left')]
        ix=u.cmd_v20
        result[name]=dict(reddening=np.percentile(u.reddening,[16,50,84]),
            n=np.histogram(u.r0,bins=edges)[0],
            selected=np.histogram(u.loc[ix,'r0'],bins=edges)[0],
            density=np.histogram2d(u.color,u.r0,bins=(cols,mag))[0].astype(int))
    reg=json.loads((path.parent/'sample_registration.json').read_text())
    result['ridge']=[b['center_color'] for b in reg['template']]
    return result

def run(df,members,modes='JL',read_phot=True):
    """Same fixed population, original J plus frozen local comparison(s)."""
    out={'modes':modes,'external':REF,'area_ratio':RATIO,'members':len(members)}
    if read_phot:out['optical']=phot_counts()
    a=df[df.strict].copy()
    visit=a['mode'].astype('string').str.startswith('joint',na=False)
    if 'joint' in a:visit &= a.joint
    a=a[visit&a.zone.eq(3)]
    q=a[a['sample']=='QSO']
    t=a[a.physical_id.isin(members.physical_id)]
    t=t.drop(columns=list((set(t.columns)&set(members.columns))-{'physical_id'})).merge(members,on='physical_id',validate='1:1')
    span=float(t.span.median()) if 'span' in t and len(t) else np.nan
    out['qso']=_qso(q,modes,span)
    if np.isfinite(span):out['span']=span
    out['joint']=len(t)
    out['flow']={}
    for name,f in [('all',members),('joint',t)]:
        out['flow'][name]={k:np.histogram(g.cmd_mag,bins=np.arange(18.,23.01,.5))[0] for k,g in [('target',f[f.on]),('control',f[~f.on])]}
    out['population']={}
    for label,h in [('bright',False),('faint',True)]:
        x=t[t.faint==h]
        u=x[x.on]
        off=x[~x.on]
        a=out['population'][label]=dict(target=means(u,modes),off=means(off,modes),
            inner=means(u[u.cmd_R.lt(.145)],modes),outer=means(u[u.cmd_R.ge(.145)],modes),
            excess=len(u)-RATIO*len(off),noise=np.sqrt(len(u)+RATIO**2*len(off)))
        a['common_support']={c:dict(on=int(u[c].nunique()),off=int(off[c].nunique()),
            shared=len(set(u[c])&set(off[c]))) for c in ('early','late','origin')}
        if 'span' in x:
            a['span']={label:np.percentile(z.span,[16,50,84]) for label,z in [('on',u),('off',off)] if len(z)}
        if len(u):a['field_fraction']=RATIO*len(off)/len(u)
        if len(u)>=10:
            a['by_core']=[means(g,modes) for _,g in u.groupby('origin') if len(g)>=10]
            a['sides']=[means(g,modes) for _,g in u.groupby(u.cmd_ra>CENTER[0]) if len(g)>=10]
            a['radial']=[]
            for lo,hi in zip(np.linspace(*TARGET,7)[:-1],np.linspace(*TARGET,7)[1:]):
                g=u[u.cmd_R.between(lo,hi,inclusive='left')]
                if len(g)>=10:a['radial'].append(dict(mid=(lo+hi)/2,**means(g,modes)))
            a['splits']={}
            masks={'outer_minus_inner':u.cmd_R.ge(.145),'east_minus_west':u.cmd_ra.gt(CENTER[0])}
            if u.origin.nunique()>=2:
                masks['largest_core_minus_other']=u.origin.eq(u.origin.value_counts().index[0])
            for name,mask in masks.items():
                if min(mask.sum(),(~mask).sum())<10:continue
                w=(mask/mask.sum()-(~mask)/(~mask).sum()).to_numpy()
                a['splits'][name]={m:moment(_arrays(u,m),w) for m in modes}
            a['shared_vs_unique']={}
            for key in ['early','late']:
                shared=set(u[key])&set(off[key])
                a['shared_vs_unique'][key]=[means(g,modes) for g in (u[u[key].isin(shared)],u[~u[key].isin(shared)])]
    out['contrast']={k:contrasts(t,modes,k) for k in ['raw','matched','background']}
    out['growth']=growth(t,modes)
    return out


def inject(data,z):
    """Override only the labels consumed by v2.13 targets before Gaia matching."""
    original=getattr(data,'_pre_cluster_labels',data.labels)
    data._pre_cluster_labels=original
    def labeled():
        tab=original()
        new=z[['physical_id','cmd_mag']].set_index('physical_id').rename(columns={'cmd_mag':'refmag'})
        new['sample']='cluster'
        return pd.concat([tab[~tab.index.isin(new.index)],new],verify_integrity=True)
    data.labels=labeled
    data.LIMITS['cluster']=len(z)+1


def preflight(B):
    """Summarise J-supported optical opportunities and physical visit metadata only."""
    B=Path(B)
    out=_regions(B)
    reg=json.loads((B/'v2.4/joint/registration/private_full_coordinate_plan.json').read_text())['cores']
    by={x['core']:x for x in reg}
    out['fields']={}
    out['entries']={}
    counts={} if 'error' in out else frozen(B).cluster_core.value_counts().to_dict()
    for name,cores in out['opportunities'].items():
        a,d=out['centres'][name]
        nrows=[]
        scans=set()
        dates=set()
        blocks=0
        for n in cores:
            src=Path(by[n]['source'])
            raw=src/'detections.csv'
            ref=B/'v2.6/visits'/(n+'.parquet')
            p=B/'v2.7/main-production/origins'/ref.name
            if not all(w.exists() for w in [p,ref,raw,B/'v2.12/production/owners'/ref.name]):continue
            v=pd.read_parquet(ref,columns=['survey','is_holdout','group','observation_time','reference','band'])
            t=v[~v.is_holdout]
            if not len(t):continue
            early=t.survey.eq('SDSS')
            scans.update(t.loc[early,'group'].astype(str).str.rsplit(':',n=1).str[0])
            nights=set(np.floor(t.loc[~early,'observation_time']).astype(int))
            dates.update(nights)
            blocks+=1
            b=pd.read_parquet(B/'v2.12/production/delta'/ref.name,
                    columns=['physical_id','ra_deg','dec_deg','scan_zone'])
            b=b[(abs(b.ra_deg-a)<.65)&(abs(b.dec_deg-d)<.48)]
            sep=np.linalg.norm(unit(b.ra_deg,b.dec_deg)-unit([a],[d]),axis=1)
            b=b[sep<2*np.sin(np.deg2rad(BACKGROUND[-1])/2)]
            if len(b):
                z=pd.read_parquet(p,columns=['physical_id','mode','span_years','r'],filters=[('status','=','finite')])
                z=b.merge(z,on='physical_id',validate='1:1')
                nrows.append(z)
            if counts.get(n,0)>0 and name=='ngc5466':
                i=t[~early&t.band.eq('i')]
                out['entries'][n]=dict(name=n,roles=['cluster'],size=raw.stat().st_size,
                    groups=i.group.nunique(),ni=i.reference.nunique(),
                    nz=t.loc[~early&t.band.eq('z'),'reference'].nunique(),nights=len(nights),
                    support=float((t.groupby('group').reference.nunique()>=12).mean()),
                    csv=(src/'validation/gaia.csv').is_file(),targets=int(counts[n]))
        summary=dict(blocks=blocks,scans=len(scans),nights=len(dates),registered=len(cores))
        if nrows:
            t=pd.concat(nrows)
            summary['all']=len(t)
            t=t[t['mode'].astype('string').str.startswith('joint',na=False)&t.scan_zone.eq(3)]
            summary['joint']=len(t)
            summary['mag']=np.histogram(t.r,bins=[18,19,20,21,22,23])[0].tolist()
            if len(t)>1:
                sky=unit(t.ra_deg,t.dec_deg)
                near=cKDTree(sky).query(sky,k=2)[0][:,1]*206264.806
                summary['neighbor2arcsec']=int((near<2.).sum())
                summary['span']=np.percentile(t.span_years,[16,50,84]).tolist()
        out['fields'][name]=summary
    return out
