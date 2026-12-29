"""Single-band signed contributions, interaction and no-retuning falsification checks."""
from .supplement_v225 import *
from . import score_v225 as score
from .stellar_work_v221 import verify as verify_switch, FLAGS
def unit(task):
    f=score.F.loc[task].reset_index(drop=True)
    p=score.P.loc[task].reset_index(drop=True)
    k=f.component.iat[0];m=old.prod.CTX[1][k]
    _,t,c,j,_,_=old.apply(f,m,old.prod.CTX[2])
    y=f[['jx','jy']].values
    truth=f[['dxe','dxn']].values
    diff=vec(j,p[['me','mn']].values)
    g=f.kind.values
    early=g=='APO/r'
    records=[]
    ext=f[['other_e','other_n']].to_numpy()
    # Recompute robust changes from the original visits. Keep the denominator if the band is absent.
    for sid,idx in f.groupby('sid').indices.items():
        a=idx[0];label=f.use.iat[a]
        def fit_delta(h):
            _,pm,H=old.trial(t[idx],y[idx]-h,c[idx],m[0],truth[idx] if label=='gaia' else None)
            return pm-ext[a] if label in ('HLC','GPS1+') else pm
        J=fit_delta(0.)
        z={'sid':sid}
        for b in BANDS:
            sel=g[idx]==b
            d=diff[idx]*sel[:,None]
            z[b[-1]+'E'],z[b[-1]+'N']=fit_delta(d) if np.any(d) else J
            z[b[-1]+'applied']=np.linalg.norm(d,axis=1).max()>1.e-5
        if label=='development':
            # End-to-end sign check: add known opposite signals and recover them using the registered sign.
            phase=np.where(np.isin(g[idx],['DECam/g','DECam/i']),1.,-1.)
            delta=phase*(~early[idx])*f.dm.to_numpy()[idx]
            signal=(j[idx]@np.array([4.,-4.]))*delta[:,None]
            yy=y[idx]+signal
            z['zero']=abs(fit_delta(y[idx]-(yy-signal))-J).max()
            z['opposite']=np.linalg.norm(fit_delta(-signal)-J)
        records.append(z)
    return pd.DataFrame(records)
def main():
    score.init()
    assert digest(D/'fits.json')==read_summary(D/'public/score.json')['fits']
    F=score.F
    use=F.use.isin(['validate','development','gaia','GPS1+','HLC','cluster','held','ordinary'])
    tasks=[g.index for _,g in F[use].groupby(['component','origin'])]
    data=[]
    for a in read_summary(D/'fits.json'):
        data.append(pd.read_parquet((D/'fit'/a).with_suffix('.pm')))
    full=pd.concat(data,ignore_index=True)
    with ProcessPoolExecutor(14,mp_context=get_context('fork')) as pool:
        q=pd.concat(pool.map(unit,tasks),ignore_index=True)
    f=full.merge(q,on='sid',validate='1:1')
    out={'visits':int(use.sum()),'zero':f.zero.max(),'opposite':f.opposite.median(),'slices':{},'switch':{}}
    for k,a in F[F.use.eq('development')&F.r.between(17,20.5)].groupby('component'):
        if len(a):
            sub=a.head(2000)
            out['switch'][k]=verify_switch(sub,dict(layers(sub,k,score.PARAM,FLAGS)))
    for (label,mag),x in f.groupby(['use',np.floor(f.r)]):
        if not 17<=mag<24 or len(x)<10:continue
        u=dict(n=len(x))
        for band in 'griz':
            h=x[x[band+'applied']]
            u[band]=dict(n=len(h),all=metrics(x,band),action=metrics(h,band) if len(h)>=10 else None)
        u['A']=metrics(x,'A')
        u['signed']=med(sum(pm(x,h)-pm(x,'A') for h in 'griz')-(pm(x,'B')-pm(x,'A')))
        if x.rawE.notna().all():
            for h in ['K','M']:
                u[h]=med(pm(x,'noNet'+h)-pm(x,'noNet')-pm(x,'off'+h)+pm(x,'A'))
        out['slices'][label,mag]=u
    print('zero',out['zero'],len(f),flush=True)
    save_json(D/'public/project.json',clean(out))
if __name__=='__main__':main()
