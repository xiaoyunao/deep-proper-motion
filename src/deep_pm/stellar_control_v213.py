"""Post-lock attribution. Never select or adopt a coefficient from this diagnostic."""
from .stellar_compare_v213 import *
from .stellar_score_v213 import metrics,trend
from .stellar_model_v213 import demean

def archived():
    p=B/'v2.12/production/private_motion.parquet'
    a=pd.read_parquet(p,columns=[ID,'fit_ids'])
    assert digest(p)==prod.OWN['motion']
    parts=[]
    for name in read_summary(W/'private_selection.json')['entries']:
        for root in (B/'v2.8/adoption',B/'v2.9/adopted/v2.8/adoption'):
            d=root/'native'/(name+'.parquet')
            if d.exists():
                assert digest(d)==read_summary(d.with_suffix('.json'))['sha']
                parts.append(pd.read_parquet(d,columns=['detection_id','instrument','band','survey','quality_flags','magnitude','magnitude_error']))
    v=pd.concat(parts,ignore_index=True).drop_duplicates('detection_id')
    f=a.explode('fit_ids').rename(columns={'fit_ids':'detection_id'})
    keep=f.detection_id.isin(v.detection_id)
    good=keep.groupby(f[ID]).transform('all')
    x=f[good].merge(v,on='detection_id',validate='1:1')
    # Reuse adopted SDSS colour support; only NSC native magnitudes need aggregation.
    ns=x[x.survey.eq('NSC')].copy()
    ns['inst']=ns.instrument.astype(str)
    keep_ns=(pd.to_numeric(ns.quality_flags,errors='coerce').fillna(255).astype(int)&252)==0
    ns=ns.loc[keep_ns & ns.magnitude.between(10,35) & (ns.magnitude_error>0) & (ns.magnitude_error<=.3)]
    photo=ns.groupby([ID,'inst','band']).magnitude.median().unstack('band').add_prefix('B')
    ns=ns.join(photo,on=[ID,'inst'])
    print('verified motion members',len(x),len(ns),flush=True)
    d=p.parent/'delta/motion.parquet'
    assert digest(d)==read_summary(d.with_suffix('.json'))['sha']
    t=x.drop_duplicates(ID).set_index(ID).join(pd.read_parquet(d,columns=[ID,'pm_e','pm_n','colour_support']).set_index(ID))
    counts={}
    for (i,b),g in ns.groupby(['inst','band']):
        k={'ksb':'90Prime','c4d':'DECam','k4m':'Mosaic3'}.get(i,i)+'/'+b
        s=MODEL.get(k,{}).get('point')
        if not s:continue
        a=g.drop_duplicates(ID)
        c=a.get('B'+s['colour'][0],pd.Series(np.nan,index=a.index))-a.get('B'+s['colour'][1],pd.Series(np.nan,index=a.index))
        counts[k]=dict(n=len(a),in_domain=int(c.between(*s['domain']).sum()))
    return dict(n=len(t),any_member=f.loc[keep,ID].nunique(),members=len(x),missingSD=int((~t.colour_support).sum()),
                speed=np.percentile(np.hypot(t.pm_e,t.pm_n),[10,50,90]),bands=counts)

def isolate(n):
    a=pd.read_parquet(OUT/(n+'.parquet'))
    if not len(a):return pd.DataFrame()
    a=a[a['sample'].isin(['test','HLC','GPS1+','QSO'])&a.zone.eq(3)&a['mode'].str.startswith('joint')]
    v=DATA.iloc[SETS[n]]
    v=v[v.sid.isin(a.sid)].sort_values(['sid','observation_time'])
    res=[]
    for k,g in v.groupby('component'):
        k=int(k)
        g=g.reset_index(drop=True)
        old=prod.CTX[-1][k]
        adopted=prod.CTX[1][k]
        idx=g.gi0.to_numpy()
        y=xy(g,'j')+adopted[2][idx]-old[2][idx]-FR.loc[g.group,['Gx','Gy']].to_numpy()
        c=xy(g)-FR.loc[g.group,['Gx','Gy']].to_numpy()
        j=jac(g)
        cov=j@(np.eye(2)[None,:,:]*(2500+g[['sigma_east_mas','sigma_north_mas']].to_numpy()[:,None,:]**2))@j.transpose(0,2,1)
        tt=years(g.observation_time)
        truth=g[['dxe','dxn']].to_numpy()
        prior=j@g[GP].to_numpy().reshape(-1,2,5)
        for sid,ix in g.groupby('sid').indices.items():
            ga=truth[ix] if g['sample'].iat[ix[0]]=='test' else None
            row={'sid':sid}
            for l,yy in [('JG',y),('bareG',c)]:
                value=refit(tt[ix],yy[ix],cov[ix],old[0],ga,None,prior[ix])[1]
                row[l+'e'],row[l+'n']=value
            res.append(row)
    if not res:return pd.DataFrame()
    return a.merge(pd.DataFrame(res),on='sid',validate='1:1')

def angles(kind):
    g=POS[POS.kind.eq(kind)]
    g=g[g.z.gt(.005)&np.isfinite(g.z)&g.proxy.notna()]
    if len(g)<40:return {}
    z=g[['ze','zn']].to_numpy()/g.z.to_numpy()[:,None]
    y=g[[k+i for k in 'CJGAH' for i in 'en']].to_numpy()
    # Intercepts would otherwise include an arbitrary constant tangent-plane translation.
    u=demean(y,[pd.factorize(g.group)[0]],np.ones(len(g)))
    proj=np.einsum('nij,nj->ni',u.reshape(len(g),5,2),z)
    out={}
    for name,t in [('colour',g.proxy),('mag',g.mag),('logsn',np.log10(g.sn.where(g.sn>0))),('distance',np.degrees(np.arctan(g.z)))]:
        w=np.asarray(t,float)
        if np.isfinite(w).sum()>40:
            out[name]=trend(w,np.c_[u,proj],np.unique(np.nanpercentile(w,[1,12,23,34,45,55,66,77,88,99])))
    return out

def run():
    global DATA,SETS,FR,MODEL,POS
    prod.setup(B)
    MODEL=read_summary(W/'model.json')['terms']
    if not (W/'motion.json').exists():
        save_json(W/'motion.json',clean(archived()))
    print('archived complete',flush=True)
    FR=pd.read_parquet(W/'private_refined.parquet')
    DATA=pd.read_parquet(GPATH,filters=[('sample','in',['test','QSO','HLC','GPS1+'])])
    SETS=DATA.groupby('origin').indices
    with ProcessPoolExecutor(32,mp_context=get_context('fork')) as pool:
        z=pd.concat(pool.map(isolate,SETS),ignore_index=True)
    out={}
    for tag,g in z.groupby('sample'):
        v={}
        for k in ('J','JG','bareG','D','L','G','A','H'):
            y=g[[k+'e',k+'n']].to_numpy()
            if tag in ['GPS1+','HLC']:y-=g[['other_e','other_n']].to_numpy()
            v[k]=metrics(y)
        out[tag]=v
    print('isolated',len(z),flush=True)
    POS=pd.concat([pd.read_parquet(p,filters=[('sample','=','test')]) for p in sorted(OUT.glob('*.positions'))])
    with ProcessPoolExecutor(10,mp_context=get_context('fork')) as pool:
        out['centered']=dict(zip(MODEL,pool.map(angles,MODEL)))
    save_json(W/'control.json',clean(out))
if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run()
