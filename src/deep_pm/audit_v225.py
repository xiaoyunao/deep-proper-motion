"""Independent readback, no writing to earlier releases or model selection."""
from .supplement_v225 import *
from .selection_v225 import parent
from .audit_v224 import anchor,cell_check
from .verifycluster_v224 import _weights,verify
from .verifyphysics_v224 import recheck
from .coordinate_metric import fit_vector_motion
from .standard_motion import icrs_motion
from scipy.stats import t as student
import deep_pm.predict_v225 as maps

def nested():
    a=parent()
    q=a[a.r.between(22,23,inclusive='left')].copy()
    s=read_summary(D/'public/selection.json')
    for name,z in [('wide',q),('hq',q[q.passes.eq(127)])]:
        for i,h in z.groupby('fold'):
            np.testing.assert_allclose(slope(h),s['folds'][name][int(i)]['s'],atol=2.e-8)
    out={}
    q['sky8']=hp.ang2pix(8,q.ra_deg,q.dec_deg,lonlat=True)
    def vals(x):
        return np.array([slope(x)[0],slope(x[x.passes.eq(127)])[0]])
    for by in ('sky8','run','night'):
        groups=pd.factorize(q[by])[0]%24
        r=np.stack([vals(q[groups!=i]) for i in np.unique(groups)])
        n=len(r)
        out[by]=dict(blocks=n,difference=vals(q)[1]-vals(q)[0],half95=np.std(r[:,1]-r[:,0],0)*np.sqrt(n-1)*student.ppf(.975,n-1))
    return out
def remeasure(f,v,draws):
    from . import score_v225 as score
    score.init()
    G=score.F
    P=score.P
    u=f[(f.use.eq('validate')&f.sector.eq(2))|f.use.eq('cluster')|f.sid.isin(f.sid[f.origin.eq(f[f.use.eq('gaia')].origin.iloc[0])&f.use.eq('gaia')])]
    out={}
    for role,h in u.groupby('use'):
        check=[]
        for _,s in G[G.sid.isin(h.sid)].groupby('sid'):
            idx=s.index
            p=P.loc[idx]
            q=h[h.sid.eq(s.sid.iat[0])]
            k=s.component.iat[0]
            m=old.prod.CTX[1][k]
            _,t,c,j,_,_=old.apply(s,m,old.prod.CTX[2])
            y=s[['jx','jy']].values
            e=s.kind.eq('APO/r').values
            grid.D=B/('v2.19' if s.split.iat[0]=='outside' else 'v2.17')
            if grid.D!=getattr(grid,'_d',None):
                grid.LOOKUP.clear();grid._d=grid.D
            grid.prepare_lookup(k)
            a,w,ok=lookup(s,k)
            np.testing.assert_allclose(a,p[['te','tn']])
            z=score.MODEL[p.fold.iat[0],'normal']
            b=shift(s,z)[0]
            err=[]
            jn=dict(layers(s,k,{},['J']))['J'][1]
            for lab,d in zip(FOUR,[a*0,b,a*e[:,None],b+a*e[:,None]]):
                fit=fit_vector_motion(y-vec(j,d),t,c,2015.5)
                x=icrs_motion(*fit.coeff,m[0])
                value=x['pm_icrs_masyr']
                if role=='gaia':
                    true=fit_vector_motion(s[['dxe','dxn']].values,t,c,2015.5,frozen_weight=fit.weight)
                    value=value-icrs_motion(*true.coeff,m[0])['pm_icrs_masyr']
                err.append(np.max(abs(pm(q,lab)-value)))
                if lab=='A':
                    resp=np.einsum('ab,bni,ndi->da',x['state_jacobian'][[1,3]],fit.influence,jn)
                    err.append(np.max(abs(resp-draws[q.index[0],0])))
                if lab=='D' and role!='validate':
                    y2=y-vec(j,d)+(j@np.array([5.,5.]))*(t-2015.5)[:,None]
                    fit2=fit_vector_motion(y2,t,c,2015.5)
                    err.append(abs(icrs_motion(*fit2.coeff,m[0])['pm_icrs_masyr']-x['pm_icrs_masyr']-5).max())
            check.append(err)
        out[role]=[len(h),np.max(check,0)]
        assert max(out[role][1])<1.e-3
    cl=f[f.use.eq('cluster')].sort_values('physical_id')
    raw=pd.read_parquet(B/'v2.23/private_cluster_check.parquet').sort_values('physical_id')
    for name,W in _weights(raw).items():
        result=read_summary(D/'public/cluster.json')['all'][name]
        for k in FOUR:
            np.testing.assert_allclose(W@pm(cl,k),result[k][:2],atol=1.e-7)
            shared=np.einsum('an,ndi->adi',W,draws[cl.index,FOUR.index(k)])
            np.testing.assert_allclose(shared.std(1,ddof=1),result[k+'common'][:2],atol=1.e-7)
    del score.F,score.P
    return out
def guards(f,v):
    out={}
    from .supplement_v225 import interval
    for k in ['validate/21','validate/22','HLC/22','GPS1+/22']:
        label,lo=k.split('/')
        q=f[f.use.eq(label)&f.r.between(int(lo),int(lo)+1,inclusive='left')].copy()
        a=read_summary(D/'public/interval.json')[k]
        # Repeat in RING8 spatial blocks, without changing the RING32 RMS estimator.
        q['block8']=hp.ang2pix(8,q.ra_deg,q.dec_deg,lonlat=True)
        vals=[]
        for _,xx in q.groupby('block8'):
            b=q.drop(xx.index)
            if len(b)<10:continue
            arr=np.array([vector(metrics(b,lab),len(b)) for lab in FOUR])
            vals.append(np.vstack([arr,contrasts(arr)]))
        if len(vals)>=2:
            n=len(vals)
            a['sky8']=dict(se=np.std(vals,0)*np.sqrt(n-1),blocks=n)
        se=[]
        for by in ['sky','scan','exp','night','sky8']:
            if by not in a or a[by]['se'] is None:continue
            se.append(np.asarray(a[by]['se'],float)*student.ppf(1-.05/8,a[by]['blocks']-1))
        out[k]=dict(half=np.max(se,0) if se else None,sky8=a.get('sky8'))
    return out
def run():
    assert os.getenv('SLURM_JOB_ID')
    out={'cold':anchor(B,A),'cells':cell_check(A),'cluster':verify(B,A),'stars':recheck(B,A)}
    out['paired']=nested()
    print('P0 OK',flush=True)
    f,v,s=collect()
    from .transfer_v225 import transfer
    out["observing_groups"]=transfer(f,v,s)
    out['guard']=guards(f,v)
    out['repeat']=remeasure(f,v,s)
    print('P3 OK',out['repeat'],flush=True)
    import gc
    del f,s
    gc.collect()
    g=data()
    # Reproduce external calibration and map independently from the locked roster
    dev=g[g.use.eq('development')]
    a=diff(dev)
    test=g[g.use.isin(['gaia','cluster','HLC','GPS1+','ordinary'])].drop_duplicates('sid')
    a=a[a.kind.eq('DECam/i')&a.pointlike&a.magok&a.r.between(17,23,inclusive='left')]
    a=a[cKDTree(xyz(test.ra_deg,test.dec_deg)).query(xyz(a.ra_deg,a.dec_deg))[0]>2*np.sin(np.deg2rad(1))]
    m=fit(a,False)
    np.testing.assert_allclose(m['beta'],read_summary(D/'public/train.json')['fits']['5normal']['DECam/i'][0]['beta'],atol=1.e-7)
    out['i']=m['beta']
    z=maps.spatial(g)
    a=g.loc[z.index,['detection_id']].join(z).merge(v[['detection_id','se','sn']],on='detection_id',suffixes=['','_stored'])
    out['scan']=[len(a),abs(a.se-a.se_stored).max(),abs(a.sn-a.sn_stored).max()]
    assert max(out['scan'][1:])<1.e-7
    out['files']={p.name:digest(p) for p in sorted((D/'public').glob('*.json')) if p.stem not in ['ledger','audit']}
    save_json(D/'public/audit.json',clean(out))
    print('AUDIT OK',flush=True)
if __name__=='__main__':run()
