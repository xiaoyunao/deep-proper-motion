"""v2.29 P2a. Fixed signed spectroscopic replay and composition diagnostics."""
import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS']:
    os.environ[k]='1'
import numpy as np, pandas as pd
import argparse,json,multiprocessing as mp,time
from pathlib import Path
import v228_pairs as vp
import v228_north as vn
SEED,DRAWS=229,2000
BANDS=('lt21','21','22','23')
ARMS=('parent','B','noStar','extra')
def emit(rows,name):
    pd.DataFrame(rows).to_csv(out/('02_zero_selection_'+name),index=False)
def dump(x,name):
    (out/('02_zero_selection_'+name+'.json')).write_text(json.dumps(vp.clean(x),allow_nan=False,separators=(',',':')))
def compact(s):
    d={}
    for k,v in s.items():
        if isinstance(v,(list,np.ndarray)):
            d[k+'E'],d[k+'N']=v
        else:d[k]=v
    return d
def describe(z):
    d=vp.describe(z)
    d['centered95']=np.quantile(np.hypot(*(z-d['median']).T),.95)
    d['rho']=np.corrcoef(z.T)[0,1] if min(d['std_pop'])>0 else np.nan
    return compact(d)
def detail(ix,m):
    z=xy[m][ix];d=describe(z)
    if m in ('T','J'):
        a,b,c=[C[k][ix].astype(float) for k in (['ve','vn','en'] if m=='T' else ['Jve','Jvn','Jcen'])]
        d.update({'cover_'+key:v for key,v in compact(vp.coverage(z,a,b,c)).items()})
        d.update(n1E=np.sum(z[:,0]**2<=a),n1N=np.sum(z[:,1]**2<=b))
    if m in ('J','X'):
        old=np.hypot(*z.T)>20;new=np.hypot(*xy['T'][ix].T)>20
        d.update(in20=np.sum(new&~old),out20=np.sum(old&~new))
    return d
def ci(reps):
    x=np.asarray(reps)
    a,b,c,d=np.nanquantile(x,[.025,.975,.00625,.99375])
    return dict(lo=a,hi=b,sim_lo=c,sim_hi=d,within03=(c>=-.3 and d<=.3),contains0=c<=0<=d,
                valid=np.isfinite(x).sum(),se=np.nanstd(x,ddof=1))
def task(pair):
    role,band=pair
    sel=roles[role]&bands[band]
    ix=np.flatnonzero(sel)
    summaries=[];intervals=[];leaves=[];matching=[];trends=[]
    if len(ix)<10:return summaries,intervals,leaves,matching,trends
    main=role in ('first','control','all','Xcommon') and band in BANDS
    points=role in ('first','control') and main
    meta=dict(role=role,band=band)
    store={};refs={}
    for arm in ARMS:
        sub=ix[arms[arm][ix]]
        if len(sub)<10:continue
        s=dict(meta,arm=arm,n=len(sub),parent=len(ix))
        methods=['T','J','TminusJ'] if main or band=='21_23' else ['T']
        if role=='Xcommon':methods+=['X','XminusT']
        for m in methods:
            d=detail(sub,m) if main or band=='21_23' else describe(xy[m][sub])
            summaries.append(dict(s,method=m,**d))
        if not main:continue
        if points:
            for k,r in vp.leave(panel,sub,['sky8','origin','run','night','dom'],['T']).items():
                arr=r.pop('T_medianE_medianN_P68_rate20',None)
                if arr is not None:
                    for j,h in enumerate(('min','max')):
                        for i,x in enumerate(['E','N','P68','tail']):r[h+x]=arr[j][i]
                leaves.append(dict(meta,arm=arm,group=k,**r))
        gs=C['blocks'][sub];cnt=np.bincount(gs,minlength=K)
        weights=bag@cnt.astype(float)
        reps={}
        for m in (methods if points else ['T']):
            z=xy[m][sub]
            for j,axis in enumerate('EN'):
                reps[m+axis]=vp.draw_rank(z[:,j],gs,bag,.5)
            if m=='T':
                r=np.hypot(*z.T)
                reps['p68']=vp.draw_rank(r,gs,bag,.68)
                reps['p95']=vp.draw_rank(r,gs,bag,.95)
                for var,f in [('frac20',r>20),('axisE',z[:,0]**2<=C['ve'][sub]),('axisN',z[:,1]**2<=C['vn'][sub])]:
                    reps[var]=(bag@np.bincount(gs,weights=f,minlength=K))/np.where(weights,weights,np.nan)
        store[arm]=reps; refs[arm]=dict(s,**vp.support(cnt))
        intervals.extend([dict(refs[arm],metric=k,**ci(v)) for k,v in reps.items()])
    for target,ref in [('noStar','B'),('extra','B'),('B','parent')]:
        if target not in store or ref not in store: continue
        for k in store[target]:
            x,y=store[target][k],store[ref][k]
            intervals.append(dict(meta,arm=target+'-'+ref,metric=k,**ci(x-y)))
            if k in ('TE','TN'):
                intervals.append(dict(meta,arm=target+'-'+ref,metric='abs'+k,**ci(abs(x)-abs(y))))
    if main:
        extra=ix[arms['noStar'][ix]]
        assert np.array_equal(xy['T'][extra][arms['B'][extra]],xy['T'][ix[arms['B'][ix]]])
        if len(extra)>20:
            for n,keys in enumerate(['sky8 mag_half','sky8 mag_half gi sd6 pointlike z','sky8 mag_half gi sd6 pointlike z runs nights baseline cam','sky8 mag_half gi sd6 pointlike z runs nights baseline cam run night dom']):
                r=vn.balance(codes,extra,arms['B'],{'T':xy['T'],'TminusJ':xy['TminusJ']},keys.split(),False)
                for arm,state in [('B','B'),('extra','rejected')]:
                    a=r[state]
                    d=dict(meta,arm=arm,level=n,keys=keys,**{k:r[k] for k in ('cells','shared','supported')})
                    d.update({k:v for k,v in a.items() if k not in ('measures','unweighted_common')})
                    for key in ('measures','unweighted_common'):
                        for m,s in a.get(key,{}).items():
                            d.update({key+'_'+m+'_'+k:v for k,v in compact(s).items()})
                    matching.append(d)
    if role in ('first','control','fresh_other','Xcommon','all','control_other') and band in BANDS+('21_23',):
        for tag,arr in series.items():
            if band=='21_23' and tag not in ('runs','status','competition','cam','baseline'):continue
            for code in np.unique(arr[ix]):
                a=ix[arr[ix]==code]
                for arm in ARMS:
                    if arm!='parent' and role in ('fresh_other','control_other'):continue
                    j=a[arms[arm][a]]
                    if len(j)<10:continue
                    z=xy['T'][j];med=np.median(z,axis=0)
                    d=dict(meta,arm=arm,axis=tag,code=code,n=len(j),parent=len(a),E=med[0],N=med[1])
                    d['nmadE'],d['nmadN']=1.4826*np.median(abs(z-med),axis=0)
                    r=np.hypot(*z.T);d['p68'],d['p95']=np.quantile(r,[.68,.95]);d['n20']=np.sum(r>20)
                    d['TmJE'],d['TmJN']=np.median(xy['TminusJ'][j],axis=0)
                    if role=='Xcommon':
                        for m in ['X','J','XminusT']:
                            d[m+'E'],d[m+'N']=np.median(xy[m][j],axis=0)
                    if tag in ('gi','decam_secz','star','z','runs','decam_gi_secz','status') and points:
                        gs=C['blocks'][j];d.update(vp.support(np.bincount(gs)))
                        if d['blocks']>=10:
                            for i,k in enumerate('EN'):
                                # Linearized cluster SE for trends. Exact block bootstrap used on decision cohorts.
                                h=max(1e-7,(np.quantile(z[:,i],.55)-np.quantile(z[:,i],.45))/.10)
                                s=np.bincount(gs,weights=np.sign(z[:,i]-med[i]))
                                d['se'+k]=np.linalg.norm(s)*h/(2*len(j))
                    trends.append(d)
    return summaries,intervals,leaves,matching,trends
def density():
    # Joint density counts, tails out of display limits retained, no individual ID.
    dx={'r':np.arange(16,24.501,.25),'gi':np.arange(-1,3.501,.25)}
    dy=np.arange(-40.,40.001,1.)
    result={}
    for role in ('first','control','Xcommon','all'):
        for arm in ARMS:
            ix=np.flatnonzero(roles[role]&arms[arm])
            for xname,xkey in [('r','r'),('gi','obs_gi')]:
                for i,k in enumerate('EN'):
                    x=C[xkey][ix];y=xy['T'][ix,i]
                    ok=np.isfinite(x)&np.isfinite(y)
                    m=np.histogram2d(x[ok],y[ok],bins=(dx[xname],dy))[0].astype(int)
                    supp=(m>0)&(m<10);lost=m[supp].sum();m[supp]=-1
                    result['_'.join((role,arm,xname,k))]=dict(n=len(x),finite=ok.sum(),missing=(~ok).sum(),
                        out=ok.sum()-lost-m[m>=0].sum(),hidden=lost,hist=m)
    dump(dict(x=dx,y=dy,order='row=x, col=y=T(E or N), histogram2d. -1 suppressed sum in hidden',groups=result),'density')
def space():
    import zero_sky as zs
    cells=C['sky32']
    masks={'all':roles['all'],'point':C['pointlike'].astype(bool),'nonpoint':~C['pointlike'].astype(bool),'B':arms['B'],'noStar':arms['noStar'],'extra':arms['extra'],'single':C['runs']==1,'multi':C['runs']>1,'Xcommon':roles['Xcommon']}
    # Use a deterministic early run split; missing key excluded.
    split=pd.util.hash_pandas_object(q.run,index=False).to_numpy()%2
    for k in [0,1]:masks['run'+str(k)]=(C['run']>=0)&(split==k)
    grids={};rows=[]
    for tag,sel in masks.items():
        for band in ('21','22'):
            j=np.flatnonzero(sel&bands[band])
            g=pd.DataFrame(dict(cell=cells[j],E=xy['T'][j,0],N=xy['T'][j,1],star=C['star'][j])).groupby('cell')
            a=g.median();a['n']=g.size();a=a[a.n>=10].copy()
            a['ring8']=zs.hp.nest2ring(8,zs.hp.ring2nest(32,a.index.to_numpy(dtype=int))//16)
            grids[(tag,band)]=a
    combined=pd.concat([a.assign(layer=tag,band=band) for (tag,band),a in grids.items()])
    combined.to_csv(out/'03_geometry_sky_selection.csv.gz')
    for tag1,tag2 in [(k,k) for k in masks]+[('run0','run1'),('run1','run0')]:
        keys=[(tag1,'21'),(tag2,'22')]
        for matched in [False,True]:
            other=(['run0','run1'] if tag1.startswith('run') else ['B','noStar'] if tag1 in ('B','noStar') else ['point','nonpoint'] if tag1 in ('point','nonpoint') else ['single','multi'] if tag1 in ('single','multi') else [])
            if matched and not other: continue
            j=grids[keys[0]].index.intersection(grids[keys[1]].index)
            if matched:
                for tag in other:
                    for band in ('21','22'):j=j.intersection(grids[tag,band].index)
            if len(j)<20:continue
            x,y=[grids[k].loc[j,['E','N']].values[:,None,:] for k in keys]
            p=grids[keys[0]].loc[j].ring8.to_numpy()
            if len(np.unique(p))<10:continue
            row=zs.cross(x,y,p,'T',229,2000)[0];row.update(layer21=tag1,layer22=tag2,matched_cells=matched)
            rows.append(row)
    pd.DataFrame(rows).to_csv(out/'03_geometry_sky_split.csv',index=False)
def main():
    global q,out,panel,C,xy,K,bag,roles,bands,arms,codes,series
    assert __debug__ and os.environ.get('SLURM_JOB_ID')
    b=Path(os.environ['b']);v=Path(os.environ['v']);out=v/'public';out.mkdir(exist_ok=True)
    args=argparse.Namespace(qso_dir=b/'v2.28/census',quality=b/'v2.23/private_quality_frozen.parquet',pilot=False,workers=4)
    q,check,_,full=vp.load_input(args)
    assert full
    dom=pd.read_parquet(args.qso_dir/'qso.parquet',columns=['physical_id','dom'])
    assert dom.physical_id.equals(q.physical_id)
    files=dict(spectra=b/'v2.9/adopted/v2.8/adoption/science/private_spectra.parquet',
               old=b/'v2.4/joint/assessment/qso/private_final_spectral_pairing.parquet',
               nominal=b/'v2.6/private_spectra/matterhorn_nominal.parquet',
               incremental=b/'v2.6/private_spectra/incremental_three.parquet',dr16q=Path(os.environ['DR16Q']))
    signatures={k:vp.sha(p) for k,p in files.items()}
    assert all(signatures[k]==v for k,v in vn.EXPECTED.items())
    z,label,warn,info=vn.redshifts(q,files,4)
    codes=vn.fields(q,z,dom.dom)
    panel=vp.Panel(q,DRAWS,SEED)
    C=panel.cols;xy=panel.xy
    xy['TminusJ']=xy['T']-xy['J'];xy['XminusT']=xy['X']-xy['T']
    C['dom']=codes['dom'];bag=panel.bag;K=bag.shape[1]
    ctrl=(q.clean_spec&q.role.eq('control')&~(q.seen25|q.seen26)).to_numpy(bool)
    point=q.pointlike.to_numpy(bool)
    roles=dict(all=np.ones(len(q),bool),Xcommon=C['matched'],first=C['fresh_point'],control=ctrl&point,
        fresh_other=C['fresh']&~point,control_other=ctrl&~point)
    for key in ['trained','confirmed','reference_used','seen25','seen26','fresh','reserve','held','holdout_reference']:
        roles['flag_'+key]=q[key].fillna(False).to_numpy(bool)
    for k in q.role.dropna().unique():roles['role_'+str(k)]=q.role.eq(k).to_numpy(bool)
    r=C['r'];bands=dict(lt21=r<21,missing=~np.isfinite(r))
    for a,b1 in [(21,22),(22,23),(23,23.5),(21,23)]:bands[str(a) if b1!=23 or a==22 else '21_23']=(r>=a)&(r<b1)
    p=q.passes.fillna(-1).to_numpy(int)
    arms=dict(parent=roles['all'],B=p==127,noStar=(p>=0)&((p&123)==123),extra=p==123)
    assert np.array_equal(arms['noStar'],arms['B']|arms['extra'])
    assert not np.any(roles['control']&roles['first'])
    target=roles['first']&bands['22']
    flow=[int((target&((p&m)==m)).sum()) for m in [0,3,7,127]]
    assert flow==[25595,22244,6412,4603]
    dic={};series={k:codes[k] for k in ['gi','z','runs','nights','baseline','sd6','pointlike']}
    for k in ['status','cam']:
        code,value=pd.factorize(q[k],sort=True)
        dic[k]=[str(x) for x in value];series[k]=code
    for k,src,edges in [('star','star',[0,.2,.4,.6,.7,.75,.8,.85,.9,.95]),('latitude','b_J_deg',[10,20,30,45,60]),('nfit','nfit',[4,6,10,20,50]),('r','r',[18,19,20,20.5,21,21.5,22,22.5,23]),('secz','secz',[1.3,1.6])]:
        x=C[src];series[k]=vn.binned(abs(x) if k=='latitude' else x,edges);dic[k]=edges
    series['competition']=C['competition'].astype(bool)
    summary=dict(inputs=signatures,reference=vp.QUALITY,release=vp.RELEASE,census=check['qso_sha256'],
        redshift=info,categories=dic,first_flow=flow,missing_pass=int((p<0).sum()),DRAWS=DRAWS,SEED=SEED,K=K,
        counts={k:v.sum() for k,v in roles.items()})
    dump(summary,'check');print('Flow, classes',flow,dic,K,flush=True)
    work=[(s,b) for s in roles for b in bands if s in ('all','first','control','Xcommon','fresh_other','control_other') or b in BANDS]
    result=[[] for _ in range(5)]
    with mp.get_context('fork').Pool(int(os.environ.get('ZERO_CPUS','8'))) as pool:
        for parts in pool.imap_unordered(task,work,chunksize=1):
            for a,c in zip(result,parts):a.extend(c)
    for entries,fn in zip(result,['moments.csv.gz','intervals.csv','delete.csv','overlap.csv','trends.csv.gz']):
        data=pd.DataFrame(entries)
        data.sort_values([k for k in ['role','band','arm','method','level','metric','group','axis','code'] if k in data],inplace=True)
        emit(data,fn)
    print('Paired, composition and trends saved',flush=True)
    density();space()
    print('P2a core done',flush=True)
if __name__=='__main__':main()
