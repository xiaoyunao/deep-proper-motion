"""Aggregate only. All alternatives use the same original ground measurements."""
from .stellar_compare_v213 import (W,ID,np,pd,ND,GPATH,OUT,os,clean,save_json,read_summary,digest,
    NAMES,ProcessPoolExecutor,get_context)
from .stellar_model_v213 import demean,sums

def metrics(y,se=None):
    r=np.linalg.norm(y,axis=1)
    med=np.median(y,axis=0)
    v=dict(n=len(r),median=med,nmad=1.4826*np.median(abs(y-med),axis=0),
           p68=np.percentile(r,68),p95=np.percentile(r,95),tail20=np.mean(r>20))
    if se is not None:
        ok=(np.isfinite(se)&(se>0)).all(1)
        if ok.any():
            v.update(n_error=ok.sum(),coverage=np.mean(abs(y[ok])<=se[ok],axis=0),se=np.median(se[ok],axis=0))
    return v

def cluster(q,labels,n=200):
    # All paired quantities use identical cluster weights.
    codes,levels=pd.factorize(labels)
    if len(levels)<3:return None
    rng=np.random.default_rng(213)
    groups=[np.asarray(x) for x in pd.Series(np.arange(len(q))).groupby(codes).indices.values()]
    vals=[]
    for _ in range(n):
        i=np.concatenate([groups[k] for k in rng.integers(len(groups),size=len(groups))])
        x=q[i]
        r=np.linalg.norm(x,axis=2)
        vals.append(np.column_stack((np.median(x,axis=0),np.percentile(r,68,axis=0),np.mean(r>20,axis=0))))
    v=np.array(vals)
    return dict(groups=len(levels),interval=np.percentile(v,[2.5,97.5],axis=0),
                paired=np.percentile(v-v[:,[1]],[2.5,97.5],axis=0))

def conditioned(y,c,m,cell):
    ok=np.isfinite(c+m)
    if ok.sum()<40:return None
    a=np.c_[c[ok],m[ok],y[ok].clip(-30,30)]
    d=demean(a,[pd.factorize(cell[ok])[0]],np.ones(len(a)))
    x=d[:,:2]
    if np.linalg.cond(x)>1000:return None
    return dict(n=len(a),slopes=np.linalg.lstsq(x,d[:,2:],rcond=None)[0])

def paired(g,boot=False):
    if len(g)<10:return dict(n=len(g))
    k=g['sample'].iloc[0]
    out=dict(n=len(g),n_groups=g.group.nunique(),origins=g.origin.nunique(),components=g.conn.nunique(),
             direct_fraction=np.mean(g.direct>0),measurement_direct=np.average(g.direct,weights=g.length))
    sets=NAMES if boot else 'CJGAH'
    a=[]
    for name in sets:
        y=g[[name+'e',name+'n']].to_numpy()
        se=g[[name+'se',name+'sn']].to_numpy()
        if k in ['HLC','GPS1+']:
            y=y-g[['other_e','other_n']].to_numpy()
            se=np.hypot(se,g[['error_e','error_n']].to_numpy())
        if name=='J':
            se=np.sqrt(g[['jsee','jsen']].to_numpy()**2+np.maximum(0,se**2-g[['Jse','Jsn']].to_numpy()**2)) if k!='test' else np.hypot(g[['jsee','jsen']].to_numpy(),g[['auxe','auxn']].to_numpy())
        a.append(y)
        v=metrics(y,se if name in 'JGAH' and k!='held' else None)
        if boot:
            v['conditional']=conditioned(y,g.gr.to_numpy(),g.r.to_numpy(),g.origin.to_numpy())
            if name in 'GAH':v['shared']=g[[name+'commone',name+'commonn']].median().values
            if k=='test':
                r=g[[name+'pme',name+'pmn']].to_numpy()-g[['mue','mun']].to_numpy() if name in 'JGAH' else None
                if r is not None:
                    v['conventional']=metrics(r)
                    if g.px.abs().lt(1).sum()>10:v['low_parallax']=metrics(r[g.px.abs().lt(1)])
        cells=pd.DataFrame(y).groupby(g.origin.to_numpy()).agg(['size','median'])
        centers=cells.loc[cells[(0,'size')]>=15,[(0,'median'),(1,'median')]].to_numpy()
        v['sky_cells']=len(centers)
        v['field']=np.sqrt(np.mean(np.sum(centers**2,axis=1))) if len(centers) else None
        out[name]=v
    if boot:
        for label in ['origin','group','night']:
            out[label]=cluster(np.stack(a,axis=1),g[label],120)
    return out

def bins(g):
    return {str(lo):g[g.r.between(lo,hi,inclusive='left')] for lo,hi in [(21,22),(22,23),(23,23.5)]}

def pm_stats(label):
    g=TABLE[TABLE['sample'].eq(label)].copy()
    usable=g['mode'].str.startswith('joint',na=False)&g.zone.eq(3)
    if label=='held':usable=g.bands.str.contains('APO/')&g.bands.str.contains('DECam|90Prime|Mosaic')&g.span.ge(1)
    out=dict(common=len(g),joint=usable.sum())
    out['strata']={}
    out['unavailable']={}
    for missing,part in [('no_observed_gi',g[g.obs_gi.isna()]),('quality',g[g.obs_gi.notna()&~g.chrom]),('all',g)]:
        out['unavailable'][missing]=dict(n=len(part),unknown_r=part.r.isna().sum(),
            with_dcr=int(part.direct.gt(0).sum()),with_static=int((part.stat+part.bright).gt(0).sum()),
            corrected_visits=int(np.round(np.sum(part.direct*part.length))),visits=int(part.length.sum()))
    main=g[usable]
    if label in ['NSConly','noSDSS','other']:
        out.update(direct=(g.direct>0).sum(),missing=(~g.chrom).sum(),missing_direct=((~g.chrom)&(g.direct>0)).sum(),
             changed=np.percentile(np.hypot(g.Ge-g.Je,g.Gn-g.Jn),[16,50,84]) if len(g) else None)
        return out
    out['all']=paired(main,True)
    for tag,b in bins(main).items():out[tag]=paired(b,True)
    for key,sub in [('no_gi',main[main.obs_gi.isna()]),('colour_measured',main[main.obs_gi.notna()]),
                 ('blue',main[main.gr<.45]),('red',main[main.gr>1.25])]:
        out['strata'][key]=paired(sub)
    for mode,a in g.groupby('mode'):
        out['strata'][mode]=paired(a)
    for col,sel in [('short',main.span.lt(10)),('long',main.span.ge(10)),('noSD',~main.chrom),
        ('direct',main.direct.gt(0)),('point',main.pointlike),('extended',~main.pointlike),
        ('90Prime',main.bands.str.contains('90Prime')),('DECam',main.bands.str.contains('DECam')),
        ('Mosaic3',main.bands.str.contains('Mosaic3')),('redshift_low',main.redshift.lt(2)),
        ('redshift_high',main.redshift.ge(2))]:
        if sel.any():out['strata'][col]=paired(main[sel])
    if label=='QSO':
        for survey in ['xiao','nsc']:
            out[survey]={}
            for mode,a in g.groupby('mode'):
                if survey=='xiao':
                    if not mode.startswith('joint'):continue
                    a=a[a.zone.eq(3)]
                cols=[survey+'_pm_e',survey+'_pm_n']
                a=a.loc[np.isfinite(a[cols]).all(axis=1)]
                for lo,b in bins(a).items():
                    if len(b)<10:continue
                    v=paired(b)
                    v['external']=metrics(b[cols].to_numpy())
                    out[survey][mode+'_'+lo]=v
    return out

def trend(x,y,edges):
    xs=np.asarray(x)
    ys=np.asarray(y)
    rows=[]
    for l,h in zip(edges[:-1],edges[1:]):
        good=(xs>=l)&(xs<h)&np.isfinite(ys).all(1)
        if good.sum()<15:continue
        t=ys[good]
        med=np.median(t,axis=0)
        rows.append([np.median(xs[good]),int(good.sum()),med,1.4826*np.median(abs(t-med),axis=0)])
    return rows

def pos_stats(kind):
    pop={}
    for label in ['test','QSO','held']:
        g=POSITIONS[(POSITIONS.kind==kind)&(POSITIONS['sample']==label)]
        g=g[np.isfinite(g.z)&g.z.gt(.005)&g.proxy.notna()]
        if len(g)<40:continue
        Z=g[['ze','zn']].to_numpy()
        x=g.proxy.to_numpy()
        # Apply the same within-source/band nuisance projection to the zenith predictor.
        X=(x-np.median(x))[:,None]*Z
        y=g[[m+i for m in 'CJGAH' for i in 'en']].to_numpy()
        if label!='test':
            X-=pd.DataFrame(X).groupby(g.sid.to_numpy()).transform('mean').to_numpy()
            y-=pd.DataFrame(y).groupby(g.sid.to_numpy()).transform('mean').to_numpy()
        v=demean(np.c_[X,y],[pd.factorize(g.group)[0]],np.ones(len(y)))
        T=v[:,:2]
        U=np.c_[-T[:,1],T[:,0]]
        denom=(T*T).sum(1)
        if denom.sum()<.001:continue
        ny=v[:,2:].clip(-180,180).reshape(-1,5,2)
        slopes=np.stack([np.einsum('nji,ni->nj',ny,t) for t in (T,U)],axis=2)
        def assess(mask):
            r=slopes[mask].sum(0)/max(1.e-8,denom[mask].sum())
            return dict(n=int(mask.sum()),response=r,p68=np.percentile(np.linalg.norm(y[mask].reshape(-1,5,2),axis=2),68,axis=0))
        result=assess(np.ones(len(g),bool))
        result.update(sources=g.sid.nunique(),nights=g.night.nunique(),groups=g.group.nunique(),direct=g.hasD.mean())
        for name in ['night','origin']:
            i,code=pd.factorize(g[name])
            if len(code)<3:continue
            weights=np.random.default_rng(213).multinomial(len(code),np.ones(len(code))/len(code),size=400)
            a=weights@sums(i,slopes).reshape(len(code),-1)
            b=weights@np.bincount(i,weights=denom)
            vals=(a/np.maximum(1e-8,b[:,None])).reshape(-1,5,2)
            result[name]=np.percentile(vals,[2.5,97.5],axis=0)
            result[name+'_absolute_change']=np.percentile(abs(vals)-abs(vals[:,[1]]),[2.5,97.5],axis=0)
        for name,sel in [('night_out',g.nightfold==0),('sky_out',g.skyfold==0),('red',x>np.percentile(x,85)),
                ('blue',x<np.percentile(x,15)),('faint',g.r>=21),('high_z',g.z>1),('supported',g.hasD)]:
            if sel.sum()>30:result[name]=assess(np.asarray(sel))
        z=Z/g.z.to_numpy()[:,None]
        yy=y.reshape(len(y),5,2)
        yp=np.einsum('nji,ni->nj',yy,z)
        result['trends']={}
        for name,vals in [('colour',x),('mag',g.mag),('logsn',np.log10(g.sn.where(g.sn>0))),('distance',np.degrees(np.arctan(g.z))),
                          ('fwhm',g.fwhm),('deviation',g.devmag),('x',g.x),('y',g.y)]:
            a=np.asarray(vals,float)
            ok=np.isfinite(a)
            if ok.sum()>80:
                result['trends'][name]=trend(a,np.c_[y,yp],np.unique(np.percentile(a[ok],np.linspace(1,99,10))))
        pop[label]=result
    return pop

def frame_audit():
    f=pd.read_parquet(W/'private_refined.parquet')
    a=pd.read_parquet(GPATH,columns=['group','kind','sid','sample','a0','a1','a2','a3','night','origin'])
    res={}
    z=a.drop_duplicates('group').set_index('group').loc[f.index]
    for k,g in z.groupby('kind'):
        v=f.loc[g.index]
        j=g[['a0','a1','a2','a3']].to_numpy().reshape(-1,2,2)
        stats=dict(groups=len(v),nights=g.night.nunique(),density=v[['Gcount','Acount']].median().to_numpy())
        for mode in 'AH':
            delta=v[[mode+'x',mode+'y']].to_numpy()-v[['Gx','Gy']].to_numpy()
            d=np.linalg.solve(j,delta[:,:,None])[:,:,0]
            stats[mode]=np.percentile(d,[10,50,90],axis=0)
            stats[mode+'centered']=np.percentile(d-pd.DataFrame(d).groupby(v.conn.to_numpy()).transform('median').to_numpy(),[10,50,90],axis=0)
        res[k]=stats
    r=a[a['sample'].isin(['anchor','ref','train'])]
    shared={}
    for k,g in a[a['sample'].isin(['test','QSO','HLC','GPS1+','held','NSConly'])].groupby('sample'):
        s=g.group.isin(f.index)
        shared[k]=dict(n=g.sid.nunique(),visits=len(g),supported=int(s.sum()),all_measurements=int(s.groupby(g.sid).all().sum()),
            training_group_fraction=g.group.isin(r.group).mean(),training_night_fraction=g.night.isin(r.night).mean())
    return dict(offsets=res,support=shared)

def run():
    global TABLE,POSITIONS
    paths=sorted(OUT.glob('*.parquet'))
    assert len(paths)==len(read_summary(W/'private_selection.json')['entries'])
    receipt=digest(W/'private_refined.parquet')
    for p in paths:
        note=read_summary(p.with_suffix('.json'))
        assert note['sha']==digest(p) and note['sign'][0]==receipt
    TABLE=pd.concat([pd.read_parquet(p) for p in paths],ignore_index=True)
    print('objects',TABLE['sample'].value_counts(),flush=True)
    assert TABLE.sid.is_unique
    j=TABLE.dropna(subset=['je','jn'])
    parity=np.hypot(j.Jpme-j.je,j.Jpmn-j.jn)/np.maximum(1,np.hypot(j.je,j.jn))
    print('parity',np.percentile(parity,[50,99,100]),flush=True)
    for k in ['HLC','GPS1+']:
        a=TABLE['sample'].eq(k)
        assert np.isfinite(TABLE.loc[a,['other_e','other_n']]).all().all()
    labels=list(TABLE['sample'].unique())
    with ProcessPoolExecutor(10,mp_context=get_context('fork')) as pool:
        z=dict(zip(labels,pool.map(pm_stats,labels)))
    save_json(W/'pm.json',clean(dict(results=z,parity=np.percentile(parity,[50,95,99,100]),n=len(j),
        inconsistent=int((parity>1e-4).sum()),source=digest(W/'model.json'))))
    print('pm done',flush=True)
    sky={}
    for k in ['test','QSO','HLC','GPS1+']:
        t=TABLE[(TABLE['sample']==k)&TABLE.zone.eq(3)&TABLE['mode'].str.startswith('joint')].copy()
        v=t[[m+a for m in 'CJGAH' for a in 'en']].to_numpy()
        if k in ['HLC','GPS1+']:v-=np.tile(t[['other_e','other_n']].to_numpy(),5)
        h=dict(n=len(t),trends={})
        for var,low,high in [('r',15,23.5),('gr',-.5,2),('obs_gi',-1,4),('span',0,25)]:
            h['trends'][var]=trend(t[var],v,np.linspace(low,high,12))
        cells=[]
        try:
            import healpy as hp
            pix=hp.ang2pix(16,t.jra.to_numpy(),t.jdec.to_numpy(),lonlat=True)
        except ImportError:
            import astropy.units as u
            from astropy_healpix import HEALPix
            pix=HEALPix(nside=16,order='ring').lonlat_to_healpix(t.jra.to_numpy()*u.deg,t.jdec.to_numpy()*u.deg)
        for cell,ix in t.groupby(pix).indices.items():
            if len(ix)>=15:cells.append([cell,len(ix),np.median(v[ix],axis=0)])
        h['sky']=cells
        sel=t.gr.between(-.5,2)
        xx=t.gr.to_numpy()[sel]
        h['density']=[np.histogram2d(xx,y,bins=[80,120],range=[[-.5,2],[-24,24]])[0].astype(int) for y in v[sel,2:6].T]
        sky[k]=h
    save_json(W/'figure.json',clean(sky))
    save_json(W/'offset.json',clean(frame_audit()))
    print('frames done',flush=True)
    POSITIONS=pd.concat([pd.read_parquet(p) for p in sorted(OUT.glob('*.positions'))],ignore_index=True)
    keys=list(POSITIONS.kind.unique())
    with ProcessPoolExecutor(10,mp_context=get_context('fork')) as pool:
        z=dict(zip(keys,pool.map(pos_stats,keys)))
    save_json(W/'position.json',clean(z))
    print('complete',flush=True)
if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run()
