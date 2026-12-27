
"""Fresh process: first 32 sealed Gaia targets, independent signed J/E0 check."""
import numpy as np
import pandas as pd

from .io import digest,read_summary
from .physics_v224 import panel, reference, xyz


def delta_map(g):
    # Common center for each origin, fixed using all members before subsampling.
    p=xyz(g.ra_deg,g.dec_deg)
    center=pd.DataFrame(p).groupby(g.origin.to_numpy()).transform('mean').to_numpy()
    a=np.deg2rad(g.ra_deg.to_numpy())
    E=np.stack((-np.sin(a),np.cos(a),np.zeros(len(a))),axis=1)
    N=np.cross(p,E)
    return dict(zip(g.sid,np.rad2deg(np.einsum('nij,nj->ni',np.stack([E,N],axis=1),p-center))))


def recheck(b,d):
    from .unified_fit_v212 import fit,apply,fit_vector_motion,icrs_motion
    from .stellar_early_v216 import GP,setup_targets
    from .astrometry import project
    from .unified_model_v212 import clean
    from .coordinate_metric import reference_covariance
    pred=d/'private_gaia_predictions.parquet'
    assert digest(pred)==read_summary(d/'public/physics_external.json')['source'][pred.name]
    gt=pd.read_parquet(d/'private_truth.parquet').set_index('sid').sort_index()
    f=panel(b,filters=[('split','=','eval'),('role','=','test')])
    f=f[f.sid.isin(gt.index)]
    assert f.member.all() and gt.physical_id.equals(f.groupby('sid').physical_id.first().reindex(gt.index))
    draw=pd.read_parquet(d/'private_gaia_sync.parquet').set_index('physical_id')
    est=pd.read_parquet(pred).set_index('physical_id')
    assert set(gt.physical_id)==set(draw.index)==set(est.index)
    model=read_summary(b/'v2.12/lock.json')['model']
    truth=gt.iloc[:32]
    f=f[f.component.isin(f.loc[f.sid.isin(truth.index),'component'])]
    stats=[]
    for k,g in f.groupby('component'):
        g=g.sort_values(['sid','observation_time'])
        gradients=delta_map(g.drop_duplicates('sid'))
        m=reference(b,k)
        for sid,u in g[g.sid.isin(truth.index)].groupby('sid'):
            u=u.reset_index(drop=True)
            setup_targets(u)
            a=truth.loc[sid]
            z=est.loc[a.physical_id,['z_e','z_n']].to_numpy(float)
            sd=u.kind.eq('APO/r').to_numpy()
            base,t,c,j,noise,p=apply(u,m,model)
            ix=u.gi0.to_numpy(int)
            y=u[['jx','jy']].to_numpy()
            sky=project(u.ra_deg,u.dec_deg,m[0])-m[2][ix]+(base-u[['cx','cy']].to_numpy())
            np.testing.assert_allclose(sky,y,atol=1.e-4,rtol=0)
            # Full production state, before projecting the five-parameter truth.
            signed=fit(y,t,c,j,sd,u.group.to_numpy(),m[0],m[3][ix],noise,p)
            pm=np.array(signed[2:4])
            cov=np.array(signed[4]).reshape(4,4)[[1,3]][:,[1,3]]
            state=fit_vector_motion(y,t,c,2015.5)
            H=icrs_motion(*state.coeff,m[0])['state_jacobian'][[1,3]]
            O=H@state.influence.reshape(4,-1)
            G=O@(j@u[GP].to_numpy().reshape(-1,2,5)).reshape(-1,5)
            cov+=G@G.T
            ext=fit_vector_motion(u[['dxe','dxn']].to_numpy(),t,c,2015.5,frozen_weight=state.weight)
            gaia=icrs_motion(*ext.coeff,m[0])['pm_icrs_masyr']
            _,resp=reference_covariance(O.reshape(2,-1,2),(m[3][ix]+noise).transpose(1,0,2))
            row=[max(abs(pm-[a.pm_e,a.pm_n])),max(abs(pm-gaia-[a.e,a.n])),
                 np.max(abs(cov-[[a.ve,a.cen],[a.cen,a.vn]])),
                 np.max(abs(resp.ravel()-draw.loc[a.physical_id].to_numpy()))]
            for mu in [np.array([5.,-5.]),gradients[sid]]:
                injected=y+(j@mu)*(t[:,None]-2015.5)
                update=fit_vector_motion(injected,t,c,2015.5)
                shifted=icrs_motion(*update.coeff,m[0])['pm_icrs_masyr']
                recovered=shifted-z-(pm-z)
                row.extend([max(abs(recovered-mu)),max(abs(recovered-(shifted-pm)))])
            stats.append(row)
    assert len(stats)==32
    lim=np.max(stats,axis=0)
    assert max(lim[:4])<1.e-6 and max(lim[4::2])<.001 and max(lim[5::2])<1.e-10
    keys='J_PM projected_residual full_E0_plus_Gaia signed_48 constant unchanged_constant gradient unchanged_gradient'.split()
    return clean(dict(n=len(stats),max_error=dict(zip(keys,lim))))
