"""Read-only trace of the angular floor and reporting change, without a new fit."""
from .group_v226 import *
from .coordinate_metric import forward_jacobian
def accounting():
    base()
    f=locked()
    sample=[];ops=[];sides=[]
    for d in parts():
        path=solution(d)
        g=readfit(path,'ground')
        x=readfit(path,'influence')
        cols='physical_id detection_id ra_deg dec_deg component night survey group exposure_id sigma_east_mas sigma_north_mas'.split()
        a=pd.read_parquet(d/'visits.parquet',columns=cols)
        v=a.merge(x,on='detection_id',validate='one_to_one')
        assert len(v)==len(a)
        for side,u in v.groupby('survey'):
            sides.append(pd.DataFrame(dict(side=side,offset=np.hypot(u.e,u.n).values,support=u.de.gt(0).values,night=u.night.notna().values)))
        v['sd']=v.survey.eq('SDSS')
        v['unit']=v.exposure_id.where(v.sd,v.night)
        v['es']=v.exposure_id.where(v.sd)
        v['en']=v.exposure_id.where(~v.sd)
        v['gg']=v.group.where(v.sd)
        v['ln']=v.night.where(~v.sd)
        ops.append(v[['physical_id','gg','es','en','ln']].drop_duplicates())
        var=np.zeros((len(v),4))
        for k,ix in v.groupby('component').indices.items():
            m=prod.CTX[1][k]
            t=v.iloc[ix]
            j=forward_jacobian(t.ra_deg,t.dec_deg,m[0])
            sig=t[['sigma_east_mas','sigma_north_mas']].values
            H=t[['h2','h3','h6','h7']].values.reshape(-1,2,2)
            q=(H@j)**2/t.weight.to_numpy()[:,None,None]
            var[ix,:2]=(q*(sig**2+2500)[:,None,:]).sum(-1)
            var[ix,2:]=2500*q.sum(-1)
        var=pd.DataFrame(var,index=v.physical_id).groupby(level=0).sum().loc[g.physical_id].values
        terms=np.stack(g['parts']).reshape(-1,5,4,4)
        common=np.diagonal(terms[:,3:].sum(1),axis1=1,axis2=2)[:,[1,3]]
        v0=var[:,:2]+common
        t=g[['physical_id','E','N','ve','vn','lever','baseline','neff','numeric','runs','nights']].copy()
        t[['se0','sn0']]=np.sqrt(v0)
        t[['fracE','fracN']]=var[:,2:]/v0
        t['ds']=abs(t.se0-np.sqrt(t.ve))>1e-7
        sample.append(t)
    u=pd.concat(ops,ignore_index=True)
    stats={}
    d=pd.concat(sides,ignore_index=True)
    for k,t in d.groupby('side'):
        stats[k]=dict(n=len(t),active=t.support.sum(),percentile=np.percentile(t.offset,[10,50,90]),missing=(~t.night).sum())
    r=tagged(pd.concat(sample,ignore_index=True),f)
    rows={};test={}
    for (stage,role,h,multi),k in r.groupby(['stage','role','half',r.runs.gt(1)]):
        if len(k)<5:continue
        v=u[u.physical_id.isin(k.physical_id)]
        rows[stage,role,h,multi]=dict(n=len(k),origins=k.origin.nunique(),scans=v.es.nunique(),groups=v.gg.nunique(),
            exposures=v.en.nunique(),nights=v.ln.nunique(),both=(k.runs.gt(1)&k.nights.gt(1)).sum(),changed=k.ds.sum(),
            percentiles=k[['baseline','neff','lever','numeric','fracE','fracN']].quantile([.1,.5,.9]).values)
    for h,k in r[r.stage.eq('test')&r.pointlike].groupby('half'):
        y=pm(k)
        s=k[['se0','sn0']].values
        V=k[['ve','vn']].values
        test[h]=dict(n=len(k),nchanged=k.ds.sum(),before=np.median(s,0),after=np.median(np.sqrt(V),0),
             one=(abs(y)<=s).mean(0),two=(abs(y)<=2*s).mean(0),corr=np.corrcoef(y.T)[0,1],
             ivw=np.average(y,weights=1/V.sum(1),axis=0),cell_mean=k.groupby('cell')[['E','N']].mean().mean().values)
    result=dict(side=stats,split=rows,test=test,changed=r.ds.sum(),n=len(r))
    for key in ['baseline','candidate']:
        b=readfit(DEV/key,'ground')
        result[key]=dict(n=len(b),nearzero=int((b.lever>0.99).sum()))
    w0,w1=[readfit(DEV/key,'influence') for key in ['baseline','candidate']]
    v=inputs(f[f.stage=='decide'])
    q=v[['physical_id','detection_id']].merge(w0[['detection_id','weight']],on='detection_id',validate='one_to_one').merge(w1[['detection_id','weight']],on='detection_id',validate='one_to_one')
    assert len(q)==len(v)==len(w1)
    diff=abs(q.weight_x-q.weight_y).groupby(q.physical_id).max()
    result['max_weight_change']=[int((diff>1e-9).sum()),*np.percentile(diff,[50,90])]
    seal('precision',result)
