"""Train one noise law on dev; threshold tests have no access to the control/test residuals."""
from .replay_v226 import *
from .metrics_v226 import *
from scipy.optimize import minimize
from .physics_v224 import xyz
from scipy.spatial import cKDTree
import healpy as hp
DEV=D/'dev'
def roster():
    f=pd.concat([pd.read_parquet(verified(d/'roles.parquet',read_summary(d/'read.json')['targets'])) for d in parts()],ignore_index=True)
    assert f.physical_id.is_unique
    if len(parts())>4:
        u=pd.read_parquet(D/'extra/allocation.parquet')
        f['prob']=f.origin.map(u.set_index('origin').prob)
    f['ip']=1/(f.prob*f.pi_in.fillna(1))
    f['fold']=(((hp.pix2ang(32,f.cell.to_numpy(),lonlat=True)[0]+36)%360)//72).astype(int)
    sky=pd.read_parquet(A/'private_gaia.parquet',columns=['ra_deg','dec_deg'])
    x=xyz(f.ra_deg,f.dec_deg)
    reserve=(norm(x-xyz(211.3637,28.5344))<=2*np.sin(np.deg2rad(1)))|(cKDTree(xyz(sky.ra_deg,sky.dec_deg)).query(x,distance_upper_bound=2*np.sin(np.deg2rad(.5)))[1]<len(sky))
    f.loc[reserve,'stage']='reserved'
    f['mag']=np.floor(f.r).astype(int)
    f['half']=np.floor(f.r*2)/2
    return f
def readfit(path,key):
    return pd.read_parquet(verified(path/(key+'.parquet'),read_summary(path/'fits.json')['hashes'][key]))
def inputs(f):
    allv=[]
    for d in parts():
        a=pd.read_parquet(verified(d/'visits.parquet',read_summary(d/'read.json')['panel']))
        allv.append(a[a.physical_id.isin(f.physical_id)].copy())
    return pd.concat(allv,ignore_index=True)
def train(q):
    q=q.copy()
    q['kind']=q.kind.fillna('unsupported')
    q['survey']=np.where(q.side==0,'SDSS','NSC')
    q['inst']=q.kind.str.split('/').str[0]
    out={};co={}
    for key in ['survey','inst','kind']:
        for val,g in q.groupby(key):
            V=g[['ve','vn']].values-2500.
            E=g[['pe','pn']].values
            cross=g.pen.values
            x,y=g.de.values,g.dn.values
            w=1/g.physical_id.map(g.physical_id.value_counts()).values
            scale=np.percentile(np.sqrt(np.maximum(0,V)),[10,90])
            group=g.unit.nunique()
            m=out[key+'/'+val]=dict(n=g.physical_id.nunique(),visits=len(g),groups=group,range=scale,valid=False)
            if group<30 or m['n']<200 or scale[1]<1.25*scale[0] or val=='unsupported':continue
            def loss(p,rows=False):
                a,b=p
                s,t=(E+V*a**2+(b*50)**2).T
                det=s*t-cross**2
                r2=(t*x*x+s*y*y-2*cross*x*y)/det
                v=w*(.5*np.log(det)+4*np.log1p(r2/6))
                return v if rows else v.sum()
            est=minimize(loss,[1.,1.],method='L-BFGS-B',bounds=[(.25,4.),(0.,3.)])
            a,b=est.x
            good=est.success and .2501<a<3.9999 and .0001<b<2.9999
            m.update(ab=[a,b*50],loss=[loss([1.,1.])/w.sum(),est.fun/w.sum()],valid=good)
            # Sandwich by physical observing group, not detections.
            eps=1.e-4
            def grad(z):
                return np.array([(loss(z+e,True)-loss(z-e,True))/(2*eps) for e in np.eye(2)*eps])
            H=np.array([(grad(est.x+e)-grad(est.x-e)).sum(1)/(2*eps) for e in np.eye(2)*eps])
            U=pd.DataFrame(grad(est.x).T).groupby(g.unit.values).sum().values
            C=U@np.linalg.pinv(H)
            m['se']=np.sqrt((C*C).sum(0))*[1,50]
            m['valid']=bool(good and np.linalg.eigvalsh(H).min()>1.e-6)
    for name,k in q.drop_duplicates('kind').set_index('kind').iterrows():
        for i in ('kind/'+name,'inst/'+k['inst'],'survey/'+k.survey):
            if out[i]['valid'] and name!='unsupported':
                co[name]=out[i]['ab'];break
    return clean(dict(law=co,models=out))
def holdstats(g,alt=False):
    x=g[['de','dn']].values
    V=cov2(g.ae,g.an,g.aen) if alt else cov2(g.pe+g.ve,g.pn+g.vn,g.pen)
    m=stat(x,V)
    r2=np.einsum('ni,nij,nj->n',x,np.linalg.inv(V),x)
    w=1/g.physical_id.map(g.physical_id.value_counts()).values
    m.update(nll=np.average(.5*np.linalg.slogdet(V)[1]+4*np.log1p(r2/6),weights=w),
             cover=np.average(r2<-2*np.log(.32),weights=w),sources=g.physical_id.nunique())
    return m
def tagged(q,f):return q.merge(f,on='physical_id',validate='many_to_one')

def comparison(a,b,f):
    # Same rows and exact same sampling weights.
    A=tagged(readfit(a,'splits'),f)
    B1=tagged(readfit(b,'splits'),f)
    qa=tagged(readfit(a,'ground'),f)
    qb=tagged(readfit(b,'ground'),f)
    ha=tagged(readfit(a,'held'),f)
    hb=tagged(readfit(b,'held'),f)
    assert np.array_equal(A.physical_id,B1.physical_id) and np.array_equal(qa.physical_id,qb.physical_id)
    assert np.array_equal(ha.unit,hb.unit)
    info={};passes=[];boot=[]
    levels,bag=spatial_blocks(f)
    for i in (21,22):
        take=A.method.eq('both')&A.mag.eq(i)&A.role.eq('star')
        w=A.ip[take].to_numpy()
        q=levels.get_indexer(A.coarse[take])
        pair=[norm(x.loc[take,['de','dn']].values) for x in (A,B1)]
        if not len(w):
            passes.append(False);continue
        p=[quant(u,w,.68) for u in pair]
        draws=[bootquant(u,q,bag,w,.68) for u in pair]
        gain=1-draws[1]/draws[0]
        boot.append(gain)
        n=w.sum()**2/(np.bincount(q,weights=w)**2).sum()
        passes.append(n>=5 and p[1]<=1.03*p[0])
        info[str(i)]=dict(n=len(w),blocks=len(np.unique(q)),effective=n,p=p,g=1-p[1]/p[0],interval=ci(gain))
        sel=qa.mag.eq(i)&qa.role.eq('dev')
        x=qa.loc[sel,['E','N']].values
        y=qb.loc[sel,['E','N']].values
        if not len(x):passes.append(False);continue
        v=[norm(u-centres(u)) for u in [x,y]]
        p0,p1=[np.quantile(o,.68) for o in v]
        delta=(norm(y)>20).astype(float)-(norm(x)>20)
        ix=levels.get_indexer(qa.coarse[sel])
        cnt=np.bincount(ix,minlength=len(levels))
        ti=(bag@np.bincount(ix,weights=delta,minlength=len(levels)))/np.maximum(1,bag@cnt)
        r0,r1=[bootquant(o,ix,bag,p=.68) for o in v]
        info[str(i)]['qso']=dict(n=len(x),p=[p0,p1],delta=delta.mean(),tail_ci=ci(ti),change_ci=ci(r1/r0-1))
        passes.append((cnt>0).sum()>=5 and p1<=1.03*p0 and delta.mean()<=.002)
    for side in (0,1):
        sel=ha.mag.lt(21)&ha.role.eq('star')&ha.side.eq(side)
        x=ha[sel]
        if not len(x):passes.append(False);continue
        ix=levels.get_indexer(x.coarse)
        w=1/x.physical_id.map(x.physical_id.value_counts()).values
        pair=[norm(o.loc[sel,['de','dn']].values) for o in (ha,hb)]
        p=[quant(u,w,.68) for u in pair]
        r0,r1=[bootquant(o,ix,bag,w,.68) for o in pair]
        info['bright'+str(side)]=dict(n=x.physical_id.nunique(),p=p,change_ci=ci(r1/r0-1))
        passes.append(len(np.unique(ix))>=5 and p[1]<=1.03*p[0])
    G=np.mean([info[str(i)]['g'] for i in (21,22) if str(i) in info])
    bound=ci(np.mean(boot,axis=0)) if boot else [None,None]
    da=readfit(a,'influence')
    db=readfit(b,'influence')
    assert da.detection_id.equals(db.detection_id)
    def change(x):
        return [int((x>1e-9).sum()),*np.percentile(x,[50,90])]
    info['changes']=dict(w=change(abs(da.weight-db.weight)),pm=change(norm((qb[['E','N']]-qa[['E','N']]).values)),
       predict=change(norm((hb[['de','dn']]-ha[['de','dn']]).values)),se=change(abs(np.sqrt(qb.ve)-np.sqrt(qa.ve))))
    ok=bool(len(boot)==2 and G>=.03 and bound[0]>0 and all(passes))
    x=ha[ha.role.eq('star')]
    e0=holdstats(x)
    e1=holdstats(x,True)
    alt=bool(e1['nll']<e0['nll'] and abs(e1['cover']-.68)<abs(e0['cover']-.68))
    return dict(metrics=info,g=G,interval=bound,guards=passes,W='W1' if ok else 'W0',E='repeat' if alt or ok else 'physical',
                E0=e0,E1=e1)
def main():
    base()
    f=roster()
    DEV.mkdir(exist_ok=True)
    g=f[f.stage.isin(['learn','decide'])].copy()
    q=inputs(g)
    sets={};nights={}
    for stage in ['learn','decide']:
        a=g[g.stage.eq(stage)]
        v=q[q.physical_id.isin(a.physical_id)]
        sets[stage]=set(v.group)
        nights[stage]=set(v.night)
        if stage=='learn':
            run(DEV/'learn',v,repeats='all')
            h=readfit(DEV/'learn','held')
            pars=train(h)
            pars['source']=digest(DEV/'learn/fits.json')
            seal('weight',pars)
            trace('frozen law',pars['law'])
        else:
            law=read_summary(P/'weight.json')['law']
            run(DEV/'baseline',v,repeats='check',error=law)
            run(DEV/'candidate',v,coef=law,repeats='all')
            verdict=comparison(DEV/'baseline',DEV/'candidate',a)
            verdict.update(law=law,train=digest(P/'weight.json'),exposure_overlap=len(sets['learn']&sets['decide']),
              night_overlap=len(nights['learn']&nights['decide']),sources=pack(g,DEV/'membership.parquet'))
            seal('error',verdict)
            trace('locked',verdict['W'],verdict['E'])
if __name__=='__main__':main()
