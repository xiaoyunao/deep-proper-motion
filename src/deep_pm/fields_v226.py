"""Use frozen trajectories only, with source-normalised repeated draws."""
from .group_v226 import *
def source_stat(a):
    x=a[['de','dn']].values
    w=1/a.physical_id.map(a.physical_id.value_counts()).to_numpy()
    out=dict(n=len(a),sources=a.physical_id.nunique(),origins=a.origin.nunique(),
             p68=quant(norm(x),w,.68),median=med(x,w),nmad=1.4826*med(abs(x-med(x,w)),w),
             p95=quant(norm(x),w,.95),tail20=np.average(norm(x)>20,weights=w))
    return out
def repeats(f):
    cols=['physical_id','origin','role','stage','half','mag','sdss_runs','star']
    f=f[(f.stage.isin(['test','stars']))&f.pointlike].copy()
    f['sample']=f.stage
    v=f[cols+['sample']]
    def rows(kind):
        return pd.concat([readfit(solution(d),kind).merge(v,on='physical_id') for d in parts()],ignore_index=True)
    split=rows('splits')
    res={};comparisons={}
    for (stage,h,m),q in split.groupby(['sample','half','method']):
        label=f'{stage}/{h}/{m}'
        if len(q)<5:continue
        r=res[label]=source_stat(q)
        r.update(moments=stat(q[['de','dn']],cov2(q.ve,q.vn,q.en)))
        if m=='single' and stage=='test':
            x=q[['a','b']].values
            y=x-q[['de','dn']].values
            w=1/q.physical_id.map(q.physical_id.value_counts()).to_numpy()
            r.update(one=quant(norm(x),w,.68),all=quant(norm(y),w,.68),nrun=q.unit.nunique())
        if m=='both':
            r['fields']=fieldcurve(q,q[['de','dn']].values)
    for k,x in split[split.method.eq('single')&split.stage.eq('test')].groupby('mag'):
        a=x[['a','b']].values
        b=a-x[['de','dn']].values
        w=1/x.physical_id.map(x.physical_id.value_counts()).to_numpy()
        comparisons[k]=dict(n=x.physical_id.nunique(),one=quant(norm(a),w,.68),all=quant(norm(b),w,.68),
          paired=quant(norm(a)-norm(b),w),number=x.groupby('physical_id').size().median())
    del split
    h=rows('held')
    errors={};corr={}
    for (stage,r,side),q in h.groupby(['sample','half','side']):
        if len(q)<5:continue
        key=f'{stage}/{r}/{side}'
        errors[key]=dict(summary=holdstats(q,True),source_weighted=source_stat(q),units=q.unit.nunique())
        for one,t in q.groupby(q.sdss_runs==1):
            if len(t)>=5:errors[key]['single' if one else 'multi']=source_stat(t)
        if side:
            # Off-diagonal residual products within night also contain common prediction.
            u=q[q['count']>1]
            if len(u):
                g=u.groupby(['physical_id','unit'])
                prod=[]
                for ax in ['de','dn']:
                    sums=g[ax].sum().values
                    ss=(u[ax]**2).groupby([u.physical_id,u.unit]).sum().values
                    n=g.size().values
                    prod.append(np.median((sums*sums-ss)/(n*(n-1))))
                corr[key]=dict(source_nights=len(n),products=prod)
    for (stage,b,m,multi),t in h.groupby(['sample','kind','mag',h['count']>1]):
        if len(t)>=5:errors[f'{stage}/{m}/{b}/{int(multi)}']=source_stat(t)
    hist=HIST/read_summary(P/'lock.json')['history']
    x=readfit(hist,'ground')
    z=readfit(hist,'held').merge(x[['physical_id','origin','use']],on='physical_id')
    for (kind,side),g in z.groupby(['use','side']):
        if len(g)>=5:errors[f'history/{kind}/{side}']=source_stat(g)
    return dict(split=res,external=comparisons,held=errors,night_cross=corr)
def real(f):
    a=joinpm(f[(f.stage=='stars')|((f.stage=='test')&f.pointlike)])
    out={};cost={}
    for (stage,mag),q in a.groupby(['stage','mag']):
        k=stage+'/'+str(mag)
        x=pm(q)
        out[k]=dict(n=len(q),fields=fieldcurve(q,x),change=stat(x-jpm(q)),half=fieldcurve(q,x-jpm(q)))
        U=[];Y=[]
        for _,v in q.groupby('origin'):
            if len(v)<5:continue
            r=conditional(v,np.ones(len(v))/len(v))
            U.append([len(v),*r['se'][0],*np.diag(r['ind'][0]),*np.diag(r['common'][0]),r['rho'][0]])
            if not Y:
                Y=[len(v),*pm(v).mean(0),*U[-1][1:]]
                save_json(D/('example_'+stage+str(mag)+'.json'),clean(dict(name=str(v.origin.iat[0]),motion=Y)))
        if U:out[k]['median_groups']=np.median(U,0)
        if stage=='test':
            t=cells(q,jpm(q),x,q.origin,5,False)
            out[k]['map']=t[['jx','jy','tx','ty','n']].values
            out[k]['sky']=sky(t,np.zeros(2))
        for name,g in q.groupby(q.runs.eq(1)):
            parts0=np.stack(g.parts).reshape(-1,5,4,4)
            s=np.diagonal(parts0,axis1=2,axis2=3)[:,:,[1,3]]
            item=dict(n=len(g),v=np.median(s,0),fractions=np.median(s/s.sum(1)[:,None,:],0),
                      lever=np.percentile(g.lever,[10,50,90]),err=np.median(np.sqrt(g[['ve','vn']]),0))
            if stage=='test':item.update(stats=stat(pm(g),variance(g)))
            cost[k+'/'+str(name)]=item
    return dict(groups=out,budget=cost)
def diagnostics(f):
    seal('diagnostics',dict(repeats=repeats(f),field=real(f)))
