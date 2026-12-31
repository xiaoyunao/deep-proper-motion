"""Read signed replay products; physical support, signed geometry and fixed-group diagnostics only."""
import os,json,time
from pathlib import Path
import numpy as np,pandas as pd
import v228_pairs as vp
M='physical_id'
stages=['raw','ref','J','T']
def true(x):return pd.notna(x)
def med(x):
    a=np.asarray(x,dtype=float);a=a[np.isfinite(a)]
    if len(a)>=10:return np.median(a)
def full(x):
    a=np.asarray(x,dtype=float);a=a[np.isfinite(a)]
    if len(a)<10:return dict(n=len(a))
    return dict(n=len(a),mean=a.mean(),median=np.median(a),nmad=1.4826*np.median(abs(a-np.median(a))),
                sd=a.std(),p16=np.quantile(a,.16),p84=np.quantile(a,.84))
def expansion(o,key,y):o.update({key+'_'+k:v for k,v in full(y).items()})
def groupings(f):
    for label,mask in [('Gaia',f.label.eq('Gaia')),('control',f.label.eq('control')&f.pointlike),
                    ('first',f.label.eq('first')&f.pointlike),('other',~f.pointlike&~f.label.eq('Gaia'))]:
        for kind,g in f[mask].groupby('kind',observed=True):
            if g[M].nunique()>=10: yield (label,kind),g
def strata(g,extra):
    yield 'full',g
    for mag,cut in [('lt21',g.r.lt(21)),('21',g.r.ge(21)&g.r.lt(22)),('22',g.r.ge(22)&g.r.lt(23)),('23',g.r.ge(23)&g.r.lt(23.5))]:
        if cut.sum()>=10:yield mag,g[cut]
    if extra:
        for col in ('ze','zn'):
            yield col+'_neg',g[g.geom&g[col].lt(0)]
            yield col+'_pos',g[g.geom&g[col].ge(0)]
        for k,cut in [('blue',g.obs_gi.lt(.5)),('middle',g.obs_gi.ge(.5)&g.obs_gi.lt(1.5)),('red',g.obs_gi.ge(1.5)),
                      ('airLo',g.sec.lt(1.3)),('airMid',g.sec.ge(1.3)&g.sec.lt(1.6)),('airHi',g.sec.ge(1.6)),
                      ('lowStar',g.star.lt(.8)),('highStar',g.star.ge(.8))]:
            yield k,g[cut]
def regression(X,Y,w,blocks,meta):
    # Group demean prior to this step if applicable. WLS no PM/outcome censoring.
    x=np.column_stack(list(X.values()))
    y=np.column_stack(list(Y.values()))
    good=np.all(np.isfinite(np.column_stack([x,y,w])),axis=1)&(w>0)
    x,y,w,blocks=x[good],y[good],np.asarray(w)[good],np.asarray(blocks)[good]
    if len(y)<20:return []
    code,ids=pd.factorize(blocks,sort=True);k=len(ids)
    scale=np.sqrt(np.average(x*x,weights=w,axis=0))
    if np.any(scale<1e-12):return []
    x=x/scale
    gram=np.zeros((k,x.shape[1],x.shape[1]));rhs=np.zeros((k,x.shape[1],y.shape[1]))
    np.add.at(gram,code,(w[:,None]*x)[:,:,None]*x[:,None,:])
    np.add.at(rhs,code,(w[:,None]*x)[:,:,None]*y[:,None,:])
    g=gram.sum(0);h=rhs.sum(0)
    rank=np.linalg.matrix_rank(g)
    meta=dict(meta,n=len(y),rank=rank,condition=np.sqrt(np.linalg.cond(g)),**vp.support(np.bincount(code)))
    if rank!=g.shape[0]:return [dict(meta,term='rank_deficient')]
    beta=np.linalg.solve(g,h)/scale[:,None]
    if k>=3:
        rng=np.random.default_rng(229)
        bag=rng.multinomial(k,np.full(k,1/k),2000)
        gg=(bag@gram.reshape(k,-1)).reshape(2000,*g.shape)
        hh=(bag@rhs.reshape(k,-1)).reshape(2000,*h.shape)
        valid=np.linalg.cond(gg)<1e10
        if np.any(valid):res=np.linalg.solve(gg[valid],hh[valid])/scale[None,:,None]
        else:res=np.empty((0,*beta.shape))
    else:res=np.empty((0,*beta.shape))
    rows=[]
    for i,name in enumerate(X):
        for j,axis in enumerate(Y):
            d=dict(meta,term=name,axis=axis,slope=beta[i,j],valid=len(res))
            if len(res)>=1800:d['lo'],d['hi']=np.quantile(res[:,i,j],[.025,.975])
            rows.append(d)
    return rows
def support(v):
    rows=[];bygroup=[];density=[]
    for (label,k),g in groupings(v):
        for stratum,f in strata(g,True):
            num=f[M].nunique()
            if num<10:continue
            d=dict(sample=label,kind=k,cut=stratum,n=len(f),n_id=num,physical=f.group.nunique(),epochs=f.epoch.nunique(),
                   blocks=f.block.nunique(),days=f.mjd.max()-f.mjd.min(),chrom=f.chrom.sum(),geom=f.geom.sum(),magok=f.magok.sum(),
                   dcr=f.dcr_on.sum(),static=f.static_on.sum(),mag=f.mag_on.sum(),local=f.active.sum(),
                   gi=med(f.obs_gi),air=med(f.sec),native_mag=med(f.magnitude),native_mag_err=med(f.magnitude_error),
                   native_usable=f.magnitude.notna().sum(),native_shape=f.morphology.between(0,1).sum(),seeing=med(f.fwhm))
            for term in ['dcr','static','mag','ref','local']:
                for ax in 'EN':expansion(d,term+ax,f[term+ax])
            for term in stages:
                for ax in 'en':expansion(d,term+ax,f[term+ax])
            for ax in ('ze','zn','dc','dm'):expansion(d,ax,f[ax])
            rows.append(d)
        # Suppress true group identifiers and fine cells; aggregate across groups after using their actual identities.
        for factor in ('group','epoch','detector_id'):
            a=g.groupby(factor,observed=True)
            z=a[M].nunique()
            l=z.index[z>=10]
            h=a[['Te','Tn','obs_gi','r','sec','ze','zn']].median().loc[l]
            d=dict(sample=label,kind=k,by=factor,groups=len(z),supported=len(l),measurements=len(g),used=a.size().loc[l].sum(),
                   largest_ids=z.max(),effective_ids=z.sum()**2/(z@z))
            for col in h:expansion(d,col,h[col])
            bygroup.append(d)
        # Independently scrub all cells below 10; retain accounting.
        for pred,xe in [('ze',np.arange(-2,2.01,.2)),('zn',np.arange(-2,2.01,.2)),('r',np.arange(15,23.51,.5)),('obs_gi',np.arange(-1,3.501,.25))]:
            for a in ('Te','Tn'):
                x,y=g[pred],g[a];valid=np.isfinite(x)&np.isfinite(y);ye=np.arange(-300,301,15)
                if pred in ('ze','zn'):valid &= g.geom
                h=np.histogram2d(x[valid],y[valid],bins=(xe,ye))[0].astype(int)
                hidden=(h>0)&(h<10)
                density.append(dict(sample=label,kind=k,x=pred,y=a,xe=xe,ye=ye,n=len(g),missing=len(g)-valid.sum(),outside=valid.sum()-h.sum(),hidden=h[hidden].sum(),count=np.where(hidden,-1,h)))
    return rows,bygroup,density
def differenced(p):
    rows=[];slopes=[]
    for (label,k),f in groupings(p):
        f=f.copy();f['dzE']=f.ze2-f.ze;f['dzN']=f.zn2-f.zn;f['L']=np.hypot(f.dzE,f.dzN)
        f['flipE']=(f.ze2*f.ze<0);f['flipN']=(f.zn2*f.zn<0)
        f['high_air']=np.maximum(f.sec,f.sec2)
        cuts=[('full',f),('lt21',f[f.r<21]),('ge21',f[f.r>=21]),('flipE',f[f.flipE]),('flipN',f[f.flipN]),('same_air',f[abs(f.sec-f.sec2)<.1]),
              ('dzEneg',f[f.dzE<0]),('dzEpos',f[f.dzE>=0]),('dzNneg',f[f.dzN<0]),('dzNpos',f[f.dzN>=0]),
              ('airLo',f[f.high_air<1.3]),('airMid',f[f.high_air.between(1.3,1.6,inclusive='left')]),('airHi',f[f.high_air>=1.6])]
        for cut,h in cuts:
            if len(h)<10:continue
            good=h.L.gt(.01)
            d=dict(sample=label,kind=k,cut=cut,n=len(h),blocks=h.block.nunique(),n_dir=good.sum(),
                   flipsE=h.flipE.sum(),flipsN=h.flipN.sum(),n_groups=len(set(h.group)|set(h.group2)),
                   dt=med(h.dt),L=med(h.L),gi=med(h.obs_gi),air=med(h.high_air))
            for tag in stages:
                e=h[tag+'e'];n=h[tag+'n'];x=h.dzE;y=h.dzN
                for direction,values in [('E',e),('N',n),('parallel',(e*x+n*y)[good]/h.L[good]),('perp',(n*x-e*y)[good]/h.L[good])]:
                    expansion(d,tag+'_'+direction,values)
            for axis in 'EN':
                for term in ('sig','network','measurement','ext'):
                    d[term+axis]=med(h[term+axis])
                d['inside'+axis]=(abs(h['T'+axis.lower()])<=np.sqrt(h['sig'+axis])).sum()
            d['sigEN']=med(h.sigEN)
            rows.append(d)
            if cut not in ('full','lt21','same_air','flipE'): continue
            a=h[good&h.obs_gi.notna()].copy()
            if len(a)<20: continue
            Y={}
            for layer in ['raw','ref','J','T']:
                e=a[layer+'e'];n=a[layer+'n']
                Y[layer+'_along']=((e*a.dzE+n*a.dzN)/a.L).values
                Y[layer+'_cross']=((n*a.dzE-e*a.dzN)/a.L).values
            X=dict(intercept=np.ones(len(a)),dz=a.L,colour=a.obs_gi-.7,r=a.r-21,interaction=a.L*(a.obs_gi-.7))
            slopes.extend(regression(X,Y,(1/(a.sigE+a.sigN)).values,a.block,dict(sample=label,kind=k,cut=cut)))
    return rows,slopes
def endpoints(v):
    # First physical early scan and first eligible late exposure per band, fixed by TT order.
    # Block-intercepts remove same early group and same late physical exposure differences.
    a=v.sort_values(['mjd','detection_id'])
    f=a[a.survey.eq('SDSS')].drop_duplicates(M).set_index(M)
    late=a[a.survey.eq('NSC')].drop_duplicates([M,'kind'])
    z=late.merge(f[['group','magnitude','magnitude_error','fwhm','Te','Tn','ze','zn','geom','Je','Jn']],left_on=M,right_index=True,suffixes=('','_early'),validate='many_to_one')
    assert len(z)==len(late)
    evidence=[];fit=[];shapes=[]
    for (label,k),g in groupings(z):
        valid=g.magnitude.notna()&g.magnitude_early.notna()&g.obs_gi.notna()&g.geom
        m=g[valid].copy()
        key=dict(sample=label,kind=k,available=len(m),parent=len(g))
        d=dict(key,groups_early=m.group_early.nunique(),groups_late=m.group.nunique(),blocks=m.block.nunique())
        if len(m)>=10:
            d.update(rho=m.magnitude.corr(m.magnitude_early),rho_old=m.magnitude.corr(m.r),
                     early_sigma=med(m.magnitude_error_early),late_sigma=med(m.magnitude_error),
                     med_late_early=med(m.magnitude-m.magnitude_early),med_ref_early=med(m.r-m.magnitude_early),
                     scatter_late_early=full(m.magnitude-m.magnitude_early)['nmad'])
            for k0 in ['ze','zn','dc','dm']:expansion(d,k0,m[k0])
        if len(m)>=20:
            m['group_pair']=pd.factorize(pd.MultiIndex.from_frame(m[['group_early','group']]))[0]
            h=m[m.groupby('group_pair')[M].transform('size')>=3].copy()
            d['paired']=len(h);d['paired_groups']=h.group_pair.nunique()
            if len(h)>=20:
                for name in ['T','J']:
                    for axis in 'en':h[name+axis]=h[name+axis]-h[name+axis+'_early']
                h['dcrE']=(h.obs_gi-.7)*h.ze;h['dcrN']=(h.obs_gi-.7)*h.zn
                for tag,xcols in [('joint',['obs_gi','magnitude_early','magnitude','dcrE','dcrN']),('historical',['obs_gi','r','dcrE','dcrN'])]:
                    ycols=['Te','Tn','Je','Jn']
                    factors=xcols+ycols
                    centered=h[factors]-h.groupby('group_pair')[factors].transform('mean')
                    fit.extend(regression({c:centered[c].values for c in xcols},{c:centered[c].values for c in ycols},np.ones(len(h)),h.block,dict(key,cut=tag)))
        evidence.append(d)
    u=v.loc[v.survey.eq('NSC')&v.magnitude.notna()].copy()
    u['valid_shape']=u.morphology.where(u.morphology.between(0,1))
    # Every fit visit represented vs subsets; native and signed pre-fit median are deliberately distinct.
    for (label,k),g in groupings(u):
        s=g.groupby(M).agg(native=('valid_shape','median'),star=('star','first'),n=('valid_shape','count'),na=('morphology','size'),fwhm=('fwhm','median'),mag=('magnitude','median'),noise=('magnitude_error','median'),stdev=('magnitude','std'))
        for name,sel in [('all',s.n>=0),('few',s.n<=2),('more',s.n>=3),('Btype',s.star>=.8),('notBtype',s.star<.8)]:
            t=s[sel]
            if len(t)<10:continue
            ok=t.dropna(subset=['native','star'])
            d=dict(sample=label,kind=k,cut=name,n=len(t),measured=len(ok),missing_shape=(t.na-t.n).sum(),
                total=t.na.sum(),to_high=((ok.native>=.8)&(ok.star<.8)).sum(),to_low=((ok.native<.8)&(ok.star>=.8)).sum())
            for k0 in ('native','star','fwhm','mag','noise','stdev'):expansion(d,k0,t[k0])
            shapes.append(d)
    return evidence,fit,shapes
def main():
    assert os.getenv('SLURM_JOB_ID') and __debug__
    v=Path(os.environ['v']);d=v/'zero';out=v/'public'
    stamp=json.loads((d/'visits.json').read_text())
    assert [vp.sha(d/p) for p in ('visits.parquet','pairs.parquet')]==stamp['hash']
    f=pd.read_parquet(d/'visits.parquet');g=pd.read_parquet(d/'pairs.parquet')
    assert f.detection_id.is_unique and not g.duplicated([M,'kind']).any()
    assert not (f.survey.eq('SDSS')&(f.dcr_on|f.static_on|f.mag_on)).any()
    tables={}
    tables['positions'],tables['groups'],density=support(f)
    tables['pairs'],tables['direction']=differenced(g)
    tables['endpoints'],tables['joint'],tables['shapes']=endpoints(f)
    for tag,rows in tables.items():
        print(tag,len(rows),flush=True)
        if len(rows):pd.DataFrame(rows).to_csv(out/('03_geometry_sky_'+tag+'.csv.gz'),index=False)
    meta={k:stamp[k] for k in ['release','hash','script','visits','pairs','law']}
    meta.update(n_identity=f[M].nunique(),n_parts=f.part.nunique(),n_core=f.origin.nunique(),n_groups=f.group.nunique(),n_blocks=f.block.nunique(),
      native=f.magnitude.notna().sum(),density=density)
    (out/'03_geometry_sky_observations.json').write_text(json.dumps(vp.clean(meta),allow_nan=False,separators=(',',':')))
if __name__=='__main__':main()
