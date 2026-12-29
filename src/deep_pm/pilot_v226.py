"""End-to-end new-block cost only. No control/test residuals here."""
from .intake_v226 import *
from .motion_v226 import fit4,held
def main():
    check()
    start=clock()
    out=D/'pilot'
    out.mkdir(exist_ok=True)
    trace('begin')
    order=pd.read_parquet(D/'order.parquet')
    pre=pd.read_parquet(D/'parent.parquet',filters=[('role','=','dev'),('component','=',0)])
    pre=pre[pre.origin.isin(order.origin)]
    trace('selection',len(pre),(pre.key_id<0).sum(),pre.sdss_runs.value_counts().head())
    u=order[order.origin.isin(pre.origin)].groupby(['density','stripe']).head(1)
    f=pre[pre.origin.isin(u.origin)].copy()
    if not f.key_id.lt(0).any():f=pd.concat([f,pre[pre.key_id.lt(0)].head(1)])
    prod.setup(B)
    trace('production')
    if not (out/'read.json').exists():
        f=addstars(f,3)
        trace('admitted',len(f))
        g,r=collect(f,out,True)
        record(out,f,g,r)
    r=read_summary(out/'read.json')
    g=pd.read_parquet(out/'visits.parquet')
    before=clock()
    h=fields(out,g)
    after=clock()
    trace('grid')
    result=[]
    for k,v in g.groupby('component'):
        local,s=lookup(out,k,v)
        m=prod.CTX[1][k]
        y,t,c,j,d,p=fit.apply(v,m,prod.CTX[2])
        y-=(j@local[:,0,:,None])[...,0]
        n=m[3][v.gi0.to_numpy()]+d+local[:,1:]@j.transpose(0,2,1)
        e=v.survey.eq('SDSS').to_numpy()
        for target,i in v.groupby('physical_id',sort=False).indices.items():
            args=[a[i] for a in (y,t,c,j,n,p)]
            z,V,*_=fit4(*args,e[i],m[0])
            night=v.night.to_numpy()[i]
            mask=night==night[0]
            hold=len(set(night))>1 and (~mask).sum()>=2
            if hold:
                r0,pr=held(*args,mask)
                assert np.isfinite(r0).all() and np.isfinite(pr).all()
            result.append((target,z,V.ravel(),hold))
    tab=pd.DataFrame(result,columns=['id','state','cov','repeat'])
    r['fit']=pack(tab,out/'parity.parquet')
    back=pd.read_parquet(out/'parity.parquet')
    np.testing.assert_array_equal(np.stack(back['cov']),np.stack(tab['cov']))
    seal('pilot',dict(inputs=r,grid=h,split=int(tab.repeat.sum()),rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        seconds=[before-start,after-before,clock()-after]))
    trace('pilot done')
if __name__=='__main__':main()
