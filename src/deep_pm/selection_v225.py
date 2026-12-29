"""Exact archived P0 regression, selection path and common-support sensitivity."""
from .lock_v225 import *
from .selection_v224 import CUTS
def parent():
    with db224() as db:
        f=db.sql(f"""select i.physical_id,p.fold,i.r,i.obs_gi,i.pm_e,i.pm_n,i.passes,i.cam,i.pointlike,
        i.run,i.night,i.span_years,i.sdss_runs,i.maximum_group_leverage,i.ve,i.vn,i.ra_deg,i.dec_deg,q.spec_r
        from read_parquet('{A}/private_qso_predictions.parquet') p join read_parquet('{A}/private_index.parquet') i using(physical_id)
        join read_parquet('{B}/v2.23/private_quality_frozen.parquet') q using(physical_id) order by physical_id""").df()
    assert f.physical_id.is_unique
    f['sky']=hp.ang2pix(32,f.ra_deg,f.dec_deg,lonlat=True)
    assert (f.fold==((hp.pix2ang(32,f.sky,lonlat=True)[0]+36)%360//72)).all()
    return f

def slope(f,r='r',within=None,w=None,shuffle=False):
    x=f[[r,'obs_gi','pm_e','pm_n']].to_numpy(float)
    ok=np.isfinite(x).all(1)
    x=x[ok]
    if len(x)<10:return None
    x[:,:2]-=[21,.7]
    wt=np.ones(len(x)) if w is None else np.sqrt(np.asarray(w)[ok])
    if within:
        codes=pd.factorize(f[within][ok])[0]
        if shuffle:
            idx=np.argsort(codes,kind='stable')
            x[idx,0]=x[np.lexsort([np.random.default_rng(225).random(len(idx)),codes]),0]
        x-=pd.DataFrame(x).groupby(codes).transform('mean').to_numpy()
    X=x[:,:2] if within else np.column_stack([np.ones(len(x)),x[:,:2]])
    if np.linalg.matrix_rank(X)<X.shape[1]:return None
    y=x[:,2:]
    v=wt
    for it in range(7):
        a=np.linalg.lstsq(v[:,None]*X,v[:,None]*y,rcond=None)[0]
        v=wt/np.maximum(1,np.linalg.norm(y-X@a,axis=1)/12)
    return a[-2:]
def row(f):
    return dict(n=len(f),valid=(f.r+f.obs_gi).notna().sum(),s=slope(f),med=f[['pm_e','pm_n']].median().values,
                faint=(f.r>=22.5).sum(),lever=f.maximum_group_leverage.median(),err=np.sqrt(f.ve+f.vn).median())
def main():
    f=parent()
    z=f[(f.r>=22)&(f.r<23)].copy()
    u=z.passes.astype(int)
    h=z[u==127]
    print('old',len(z),len(h),slope(z),slope(h),flush=True)
    assert [len(z),len(h)]==[72399,8097]
    assert np.allclose(slope(h)[0],[.229641536,-.629885063])
    out=dict(code=digest(Path(__file__)),cuts={},balance=[],control={},folds={},half={})
    for j,name in enumerate(CUTS):
        bit=1<<j
        out['cuts'][name]={k:row(z[m]) for k,m in dict(add=u&bit==bit,cumulative=u%(bit*2)==bit*2-1,
            withdraw=u|bit==127,excluded=u==127-bit,fail=u&bit==0).items()}
    for name,v in [('wide',z),('hq',h),('excluded',z[u!=127])]:
        out['folds'][name]=[row(a) for _,a in v.groupby('fold')]
        base=f if name=='wide' else f[f.passes.eq(127)==(name=='hq')]
        out['half'][name]=[[i,row(a)] for i,a in base.groupby(np.floor(base.r*2)/2) if 19<=i<=23]
        out['control'][name]=dict(base=row(v),phot=slope(v,'spec_r'),spec_n=np.isfinite(v.spec_r).sum(),
            rebin=slope(base[base.spec_r.between(22,23,inclusive='left')],'spec_r'),
            shift=(v.spec_r-v.r).quantile([.1,.5,.9]).values)
        for g in ['run','night','sky','fold']:
            counts=v[g].value_counts()
            def group(i):
                return slope(v[v[g]!=i])[0]
            # Delete all members of a block together. Representative scan/night only.
            a=pd.factorize(v[g])[0]%32
            vals=np.array([slope(v[a!=i])[0] for i in np.unique(a)])
            out['control'][name][g]=dict(n=len(counts),effective=len(v)**2/(counts**2).sum(),within=slope(v,within=g),
                placebo=slope(v,within=g,shuffle=True),uniform=slope(v,w=1/v[g].map(counts)),
                jk95=1.96*np.std(vals,axis=0)*np.sqrt(len(vals)-1))
    z['bin']=np.floor(z.r*4)
    z['clr']=np.floor(z.obs_gi/.5)
    z['years']=np.floor(z.span_years/4)
    z['multi']=z.sdss_runs.gt(1)
    z['hq']=u.eq(127)
    for by in ['sky','sky bin','sky bin clr','sky bin clr years multi','sky bin clr years multi cam pointlike','run','night','run night','sky run night']:
        a=z.dropna(subset=by.split()).copy()
        a['key']=a.groupby(by.split()).ngroup()
        n=a.groupby('key').hq.transform('sum')
        j=a[a.hq | (n>0)].copy()
        j=j[j.groupby('key').hq.transform('mean')<1]
        if len(j)<10:continue
        w=j.groupby('key').hq.transform('mean')
        out['balance'].append(dict(by=by,common=row(j),hq=row(j[j.hq]),matched=slope(j,w=w),neff=w.sum()**2/(w*w).sum(),
            within=slope(j,within='key'),hq_within=slope(j[j.hq],within='key')))
    print(out['cuts']['error'],flush=True)
    save_json(D/'public/selection.json',clean(out))
if __name__=='__main__':main()
