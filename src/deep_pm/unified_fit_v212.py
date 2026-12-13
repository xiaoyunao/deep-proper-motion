"""Refit ordered retained measurements. Preserve common calibration covariance separately."""
import numpy as np
import pandas as pd
from .coordinate_metric import fit_vector_motion,forward_jacobian,native_covariance
from .standard_motion import icrs_motion
from .astrometry import years
from .chromatic_visits_v29 import geometry,measured_colours,SDSS
from .unified_model_v212 import design,support,CORE
from .closure_scope_v210 import locate

def stable_output(cov,scale):
    """Limit roundoff in extrapolated near-singular states; never mask a resolved negative eigenvalue."""
    cor=cov/scale[:,None]/scale
    try:
        np.linalg.cholesky(cor)
        return cov,False
    except np.linalg.LinAlgError:
        # Tiny time spans make PM and epoch position indistinguishable at
        # float64 precision. Preserve all four marginal variances exactly.
        sym=(cor+cor.T)*.5
        eps=np.finfo(float).eps
        if np.linalg.eigvalsh(sym)[0] < -64*eps or np.max(abs(cor-cor.T))>64*eps:raise
        out=(cov+cov.T)*.5*(1-96*eps)
        np.fill_diagonal(out,np.diag(cov))
        np.linalg.cholesky(out/scale[:,None]/scale)
        return out,True

def fit(x,t,c,j,early,group,center,refdraw,coefdraw,photo):
    model=fit_vector_motion(x,t,c,2015.5)
    state=icrs_motion(model.coeff[0],model.coeff[1],center)
    h=np.einsum('ij,jna->ina',state['state_jacobian'],model.influence)
    pooled=(refdraw+coefdraw).transpose(1,0,2)
    effect=np.einsum('ina,dna->di',h,pooled)
    effect-=effect.mean(0)
    common=effect.T@effect/47
    phot=np.einsum('ina,nap->ip',h,photo)
    photcov=phot@phot.T
    hpm=h[[1,3]]
    floor=2500.*(j@j.transpose(0,2,1))
    dv=np.einsum('ani,nij,anj->an',hpm,c-floor,hpm)/model.weight
    df=np.einsum('ani,nij,anj->an',hpm,floor,hpm)/model.weight
    cov=np.einsum('ani,nij,bnj->ab',h,c/model.weight[:,None,None],h)+common+photcov
    diag=np.diag(cov)
    if np.any(diag<=0) or not np.isfinite(cov).all():raise ValueError('unresolved state')
    scale=np.sqrt(diag)
    cov,adjusted=stable_output(cov,scale)
    names,idx=np.unique(group,return_inverse=True)
    a=np.bincount(idx.ravel(),weights=np.linalg.norm(hpm,axis=(0,2)))
    separated=np.einsum('ina,nda->di',hpm,refdraw)
    var=separated.var(0,ddof=1)
    cross=common.diagonal()[[1,3]]-var-(effect[:,[1,3]]-separated).var(0,ddof=1)
    return (*state['position_deg'],*state['pm_icrs_masyr'],cov.ravel(),
        dv[:,early].sum(1),dv[:,~early].sum(1),df.sum(1),var,
        photcov.diagonal()[[1,3]],common.diagonal()[[1,3]]-var-cross,cross,
        names[a.argmax()],a.max()/a.sum(),model.chi2/(2*len(t)-4) if len(t)>2 else None,adjusted)

COLUMNS=['ra_deg','dec_deg','pm_e','pm_n','cov4','sdss_var','nsc_var','floor_var',
         'shared_reference_var','photometric_var','direct_coefficient_var','reference_coefficient_cross',
         'dominant_group','maximum_group_leverage','reduced_mahalanobis','cov_roundoff']

def apply(v,m,model):
    j=forward_jacobian(v.ra_deg,v.dec_deg,m[0])
    s=native_covariance(v[['sigma_east_mas','sigma_north_mas']],50.)
    c=j@s@j.transpose(0,2,1)
    X=design(v,model['terms'])
    a=j@X
    coeff=np.asarray(model['coefficient'])
    xy=v[['cx','cy']].to_numpy()-a@coeff
    dev=np.array(model['reference_shift'])+model['noise']
    draws=(a@dev.T).transpose(0,2,1)
    del a
    photo=np.zeros((len(v),2,2))
    for h,(p,var) in enumerate([('dc',np.sqrt(v.p22.to_numpy())),('dm',v.magnitude_error_median.where(v.magok,0).to_numpy())]):
        d=v.copy(deep=False)
        d[p]=v[p]+1.
        photo[:,:,h]=((design(d,model['terms'])-X)@coeff)*var[:,None]
    return xy,years(v.observation_time),c,j,draws,j@photo

def visits(block,raw):
    a=block[['physical_id','fit_ids','r','magnitude_error_median']].explode('fit_ids')
    a=a.rename(columns={'fit_ids':'detection_id'})
    v=pd.concat([a.reset_index(drop=True),raw.reindex(a.detection_id).reset_index(drop=True)],axis=1)
    if v.survey.isna().any():raise ValueError('absent signed visit')
    return v

def batch(block,raw,ctx):
    groups,models,model,geo,prior=ctx
    f=visits(block,raw)
    a=geometry(f,groups,models)
    if 'gi' not in a:
        a=a.join(measured_colours(a.detection_id[a.survey.eq('SDSS')],SDSS),on='detection_id')
    for field in ['gi']:
        a['obs_'+field]=a.groupby('physical_id',sort=False)[field].transform('median')
    g=a.var_gi.groupby(a.physical_id,sort=False)
    n=g.transform('count')
    a['p22']=g.transform('sum')*np.where(n>2,np.pi/2,1)/n.where(n>0)**2
    a=support(a)
    a['is_core']=a.kind.isin(CORE)
    a['has_k']=a.chrom&a.geom&a.kind.isin(CORE)
    a['has_l']=a.chrom&a.pointlike&a.kind.isin(CORE)
    a['has_m']=a.magok&a.pointlike&a.kind.isin(CORE)
    out=[];parity=[]
    for k,v in a.groupby('component',sort=False):
        k=int(k);m=models[k];v=v.reset_index(drop=True)
        xy,t,c,j,draws,photo=apply(v,m,model)
        gid=v.gi0.to_numpy()
        early=v.survey.eq('SDSS').to_numpy()
        gn=v.group.to_numpy()
        ids=v.physical_id.to_numpy()
        rows=[]
        bounds=np.r_[0,1+np.flatnonzero(ids[1:]!=ids[:-1]),len(ids)]
        for i,b in enumerate(bounds[:-1]):
            ix=slice(b,bounds[i+1])
            y=fit(xy[ix],t[ix],c[ix],j[ix],early[ix],gn[ix],m[0],
                  m[3][gid[ix]],draws[ix],photo[ix])
            rows.append(y)
            if i==0:
                x0=v[['cx','cy']].to_numpy()[ix]+(m[2][gid[ix]]-prior[k][2][gid[ix]])
                old=fit_vector_motion(x0,t[ix],c[ix],2015.5)
                pm=icrs_motion(*old.coeff,m[0])['pm_icrs_masyr']
                oldpm=block.loc[block.physical_id==ids[b],['pm_e','pm_n']].to_numpy()[0]
                parity.append(np.linalg.norm(pm-oldpm)/max(1.,np.linalg.norm(oldpm)))
        z=pd.DataFrame(rows,columns=COLUMNS)
        z['physical_id']=ids[bounds[:-1]]
        assert z.physical_id.is_unique
        z['component']=k
        z['scan_zone']=locate(z.ra_deg.to_numpy(),z.dec_deg.to_numpy(),*geo)
        status=v.groupby('physical_id',sort=False).agg(n_k=('has_k','sum'),n_l=('has_l','sum'),
          n_m=('has_m','sum'),n_core=('is_core','sum'),
          pointlike=('pointlike','first'),colour_support=('chrom','first'),mag_support=('magok','first'),
          obs_gi=('obs_gi','first'))
        out.append(z.join(status,on='physical_id'))
    result=pd.concat(out,ignore_index=True)
    if not result.physical_id.is_unique or len(result)!=len(block):raise ValueError('cross-graph identity')
    if max(parity)>1.e-4:raise ValueError(('control discrepancy',max(parity)))
    return result,max(parity)
