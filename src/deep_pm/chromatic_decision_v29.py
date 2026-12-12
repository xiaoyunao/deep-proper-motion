"""Compare fixed held position responses and paired ground motions without reselection."""
import os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from .chromatic_model_v29 import design,regress,support
from .chromatic_pilot_v29 import pm_summary
from .exposure_catalogues import coordinates
from .io import digest,read_summary,save_json
from .mode_validation_v26 import spectral_parent

def redshift(b,frame):
    parent,_=spectral_parent(b)
    use=frame.loc[frame['sample'].eq('QSO'),['physical_id','q']].drop_duplicates()
    pos=parent.iloc[use.q.to_numpy(int)]
    mh=pd.read_parquet(b/'v2.6/private_spectra/matterhorn_nominal.parquet',columns=['ra','dec','Z','isolated_target'])
    d,i=cKDTree(coordinates(mh.ra,mh.dec)).query(coordinates(pos.ra,pos.dec),k=2)
    arc=np.rad2deg(2*np.arcsin(np.minimum(1,d/2)))*3600
    accepted=(arc[:,0]<.5)&(arc[:,1]-arc[:,0]>.3)&mh.isolated_target.to_numpy()[i[:,0]]
    use['idx']=i[:,0]
    use['Z']=mh.Z.to_numpy()[i[:,0]]
    use=use.loc[accepted]
    return use.loc[~use.idx.duplicated(keep=False)].set_index('physical_id').Z

def positions(f,fit):
    f=f.loc[f.supported].copy()
    f['tan']=np.hypot(f.ze,f.zn)
    f=f.loc[(f.tan>1.e-6)].reset_index(drop=True)
    y=f[['east','north']].to_numpy()
    delta=np.zeros_like(y)
    for i in range(0,len(f),50000):
        sl=slice(i,i+50000)
        delta[sl]=design(f.iloc[sl],fit['terms'])@fit['coefficient']
    f['prediction_e'],f['prediction_n']=delta.T
    # Stellar external positions and stationary-source cross-night references
    # have different meanings. No stellar PM constraint enters the PM fit.
    absolute=f['sample'].eq('DR3').to_numpy()
    f['independent']=absolute | f.groupby('physical_id').night.transform('nunique').gt(1)
    for tag,values in [('raw',y),('new',y-delta)]:
        z=f[['ze','zn']].to_numpy()/f.tan.to_numpy()[:,None]
        for j,axis in enumerate('en'):
            x=pd.Series(values[:,j])
            tot=x.groupby(f.physical_id)
            within=x.groupby([f.physical_id,f.night])
            denom=tot.transform('size')-within.transform('size')
            center=(tot.transform('sum')-within.transform('sum'))/denom.where(denom>0)
            f[tag+axis]=np.where(absolute,x,x-center)
        f[tag+'par']=f[tag+'e']*z[:,0]+f[tag+'n']*z[:,1]
        f[tag+'perp']=f[tag+'n']*z[:,0]-f[tag+'e']*z[:,1]
    f['predictor']=f.tan*f.dc
    return f.loc[f.independent]

def trends(f):
    rows=[]
    for (role,kind),g in f.groupby(['role','kind']):
        g=g.copy()
        g['seeing']=g.fwhm.where(g.fwhm.between(.3,5))
        g['session_mag']=g.magnitude.where(g.magnitude.between(12,30))
        g['seeing']=g.seeing.fillna(g.seeing.median()).fillna(0.)
        g['variation']=g.session_mag-g.groupby('physical_id').session_mag.transform('median')
        g['variation']=g.variation.fillna(0.)
        g['point']=g['shape'].eq('point').astype(float)
        g['seeing_shape']=g.seeing*g.point
        g['zline']=g.Z.fillna(0.) if 'Z' in g else 0.
        fields=['predictor','dc','dm','seeing','variation','point','seeing_shape','zline']
        outputs=[t+x for t in ['raw','new'] for x in ['par','perp','e','n']]
        g=g.loc[g.groupby('group').physical_id.transform('nunique')>=3].dropna(subset=outputs+fields)
        if len(g)<40 or g.night.nunique()<3:
            continue
        y=g[outputs].clip(-600,600)
        x=g[fields]
        x=(x-x.groupby(g.group).transform('mean')).to_numpy()
        y=(y-y.groupby(g.group).transform('mean')).to_numpy()
        w=1./g.groupby('physical_id').physical_id.transform('size').to_numpy()
        inv=np.linalg.pinv(x.T@(w[:,None]*x),rcond=1.e-8)
        beta=inv@(x.T@(w[:,None]*y))
        residual=y-x@beta
        night=pd.factorize(g.night)[0]
        se=[]
        for v in residual.T:
            tmp=np.zeros((night.max()+1,len(fields)))
            np.add.at(tmp,night,x*(w*v)[:,None])
            se.append(np.linalg.norm(tmp@inv,axis=0))
        rows.append(dict(role=role,kind=kind,n=len(g),sources=g.physical_id.nunique(),
          groups=g.group.nunique(),nights=g.night.nunique(),fields=fields,outputs=outputs,
          rank=np.linalg.matrix_rank(x),coefficient=beta,se=np.array(se).T,
          marginal_par=np.linalg.lstsq(np.column_stack([np.ones(len(g)),g.predictor]),g.rawpar,rcond=None)[0][1],
          median_mag_err=g.magnitude_error.dropna().median() if g.magnitude_error.notna().any() else None))
    return rows

def common(f):
    # Direct standardization: cap each class's contribution at the smaller
    # number of distinct sources in a shared coarsened cell.
    g=f.loc[f.role.isin(['held','final'])&f.fwhm.between(.3,5)].copy()
    g['colour_bin']=np.floor(g.dc/.5)
    g['mag_bin']=np.floor(g.r)
    g['seeing_bin']=np.floor(g.fwhm)
    g['geometry_bin']=np.floor(g.tan/.5)
    output=[]
    for kind,k in g.groupby('kind'):
        cols=['colour_bin','mag_bin','seeing_bin','geometry_bin']
        cells=k.groupby(cols+['role']).physical_id.nunique().unstack('role').dropna()
        if not {'held','final'}<=set(cells.columns) or not len(cells):
            continue
        cells['mass']=cells[['held','final']].min(axis=1)
        for role,t in k.join(cells.mass,on=cols,how='inner').groupby('role'):
            wt=t.mass/t.groupby(cols).mass.transform('size')
            ids=wt.groupby(t.physical_id).sum()
            output.append(dict(kind=kind,role=role,cells=len(cells),n=len(ids),groups=t.group.nunique(),
                       nights=t.night.nunique(),ess=ids.sum()**2/(ids**2).sum(),
                       means=np.average(t[['rawpar','rawperp','newpar','newperp']],weights=wt,axis=0)))
    return output

def run(b):
    root=b/'v2.9'
    choice=read_summary(root/'selection.json')
    label=choice['choice']
    fit=read_summary(root/('fit_'+label+'_all.json'))
    test=read_summary(root/'pm_endpoint.json')
    assert test['selection']==digest(root/'selection.json')
    a=pd.read_parquet(root/'private_pilot.parquet')
    a['Z']=a.physical_id.map(redshift(b,a))
    g=pd.read_parquet(root/'private_galaxies_cg.parquet')
    stars=pd.read_parquet(root/'private_dr3.parquet')
    qa=a.loc[a.role.eq('final')]
    kinds=support(qa)
    allowed=set(kinds.index[kinds.fit])&{k for k,t in fit['terms']}
    # Keep the gauge even if its own term is zero in the static contrast.
    allowed.add('APO/r')
    measured,_=regress(qa,allowed,label)
    coeff={tuple(t):v for t,v in zip(fit['terms'],fit['coefficient'])}
    check={}
    for family,types in [('geometry',['dcr']),('static',['ce','cn','me','mn','se','sn'])]:
        j=[i for i,t in enumerate(measured['terms']) if t[1] in types]
        if j:
            u=measured['coefficient'][j]
            v=np.array([coeff.get(tuple(measured['terms'][i]),0.) for i in j])
            w=1/np.maximum(1.,np.diag(measured['cov'])[j])
            check[family]=[np.sqrt(np.average(d*d,weights=w)) for d in [u,u-v]]
    subsets=[a.loc[a.role.isin(['train','final'])],g.loc[g.is_holdout],stars]
    cols=['physical_id','role','sample','kind','group','night','r','refmag','cell','Z','dc','dm','shape',
          'sec_z','tan','magnitude','magnitude_error','fwhm','predictor','ra_deg','dec_deg','observation_time',
          'prediction_e','prediction_n','rawe','rawn','newe','newn','rawpar','rawperp','newpar','newperp']
    data=pd.concat([positions(q,fit).reindex(columns=cols) for q in subsets],ignore_index=True)
    output=root/'private_positions.parquet'
    data.to_parquet(output,index=False)
    table=trends(data)
    diagnostics=[]
    for (k,t),z in data.loc[data.role=='final'].groupby(['kind',pd.cut(data.Z,[-np.inf,1,2,np.inf])],observed=True):
        if len(z)>=20:
            diagnostics.append(dict(kind=k,z=str(t),n=z.physical_id.nunique(),groups=z.group.nunique(),
                         median=z[['rawpar','rawperp','newpar','newperp']].median().tolist()))
    eiv=[]
    for col in ['ri','gi']:
        phot=a.loc[a.role.eq('train')].dropna(subset=[col,'var_'+col])
        for lo in [18,19,20,21,22,23]:
            p=phot.loc[phot.r.ge(lo)&phot.r.lt(lo+1)]
            av=p.groupby('physical_id')[col].median()
            meanvar=(p.groupby('physical_id')['var_'+col].sum()/p.groupby('physical_id').size()**2)
            if len(av)>=50:
                eiv.append(dict(colour=col,r=lo,n=len(av),variance=av.var(),noise=meanvar.mean(),
                   approximate_reliability=1-meanvar.mean()/av.var()))
    dev=choice['development']
    guards=dict(primary_and_bounds=bool(test['passed']),rank=fit['rank']==fit['dimensions'],
            position=bool(check) and all(after<before for before,after in check.values()),
            group_and_sky=all(dev[k][label] is not None and dev[k]['base'] is not None and
                 dev[k][label]<dev[k]['base'] for k in ('night','cell')))
    save_json(root/'decision.json',dict(choice=label,adopted=label if all(guards.values()) else 'C0',
       checks=guards,held_response=check,held_fit=measured,paired_sha=digest(root/'pm_endpoint.json'),
       positions_sha=digest(output),conditional=table,standardized=common(data),redshift=diagnostics,
       attenuation=eiv,scope='Held zero-PM fit is diagnostic only. The primary endpoint uses free, ground-only PM.'))
    print('Adoption',label,guards,check)

if __name__=='__main__':
    assert os.environ.get('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
