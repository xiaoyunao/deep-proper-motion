"""Completeness of released operators and group diagnostics from fixed signed rows only."""
from .group_v226 import *
from .catalogue_v226 import Research

def check_parts():
    check()
    c=Research(D/'solution.json')
    assert digest(D/'solution.json')==read_summary(P/'audit.json')['solution']
    x=c.index
    k=x[x.stage!='history']
    rows=dict(n=len(k),early=int(k.early_local.gt(0).sum()),late=int(k.late_local.gt(0).sum()),
      dual=int((k.early_local.gt(0)&k.late_local.gt(0)).sum()),complete=k.status.value_counts().to_dict(),
      full=x.status.value_counts().to_dict(),source=k.groupby('component').size().to_dict())
    sensitivity={};shapes=[];cross=[];out=[]
    rel=read_summary(P/'lock.json')
    for d in parts()+[HIST]:
        hist=d==HIST
        path=HIST/rel['history'] if hist else solution(d)
        g=readfit(path,'ground')
        terms=np.stack(g.parts).reshape(-1,5,4,4)
        V=np.stack(g['cov']).reshape(-1,4,4)
        a=np.stack(g.separate).reshape(-1,3,4)
        resid=V-terms.sum(1)
        C=np.diagonal(terms[:,3],axis1=1,axis2=2)
        assert np.isfinite(V).all() and np.linalg.eigvalsh(V).min()>0
        cross.append(np.c_[a[:,0,1],a[:,1,1],a[:,2,1],C[:,1]-a[:,:,1].sum(1),
                           a[:,0,3],a[:,1,3],a[:,2,3],C[:,3]-a[:,:,3].sum(1)])
        shapes.append([len(g),np.linalg.eigvalsh(V).min(),abs(resid).max(),np.max(abs(resid)/np.maximum(1.e-10,abs(V))),
             abs(V-V.transpose(0,2,1)).max(),abs(g.rho).max(),g.numeric.max()])
        if hist:continue
        a=pd.read_parquet(d/'visits.parquet',columns=['physical_id','detection_id','survey','observation_time'])
        p=readfit(path,'influence')
        a=a.merge(p[['detection_id','de','neff','largest','weight']],on='detection_id',validate='one_to_one')
        a['weak']=(a.de>0)&((a.largest>.25)|(a.neff<5))
        a['month']=((a.observation_time-51544.5)%365.25//91.3125).astype(int)
        for key,v in a.groupby('survey'):
            sensitivity[d.name,key]=dict(measurements=len(v),weak=int(v.weak.sum()),sources=v[v.weak].physical_id.nunique(),
                peak=v.largest.max(),p95=v.largest.quantile(.95))
        z=a.groupby('physical_id').agg(weak=('weak','max'),season=('month','nunique'),minweight=('weight','min'))
        q=k[k.part==d.name].merge(g[['physical_id','E','N','runs','nights','nfit','neff','lever','ve','vn']],on='physical_id',
                                suffixes=('_idx',''),validate='one_to_one').join(z,on='physical_id')
        out.append(q[q.stage=='stars'])
    t=pd.concat(out,ignore_index=True)
    t['speed']=norm(pm(t))
    stats={}
    for name,mask in [('all',np.ones(len(t),bool)),('motion100',t.speed>100),('weak',t.weak),('weight_lt_0.25',t.minweight<.25),
                      ('one_season',t.season==1),('multi_season',t.season>1),('high_leverage',t.lever>.8)]:
        u=t[mask]
        stats[name]=dict(n=len(u),origins=u.origin.nunique(),split=(u.runs.gt(1)&u.nights.gt(1)).sum())
        if len(u)>9:stats[name].update(median=u[['ve','vn','lever','neff']].median().values)
    z=np.vstack(cross)
    rows.update(n_tables=shapes,cross=np.percentile(z,[10,50,90],axis=0),support=sensitivity,ordinary=stats)
    seal('checks',rows)
