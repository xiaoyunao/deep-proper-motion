"""Final validation on fixed members with separate full-common / union denominators."""
import hashlib
from . import stellar_frames_v213 as ker
from .stellar_graph_v214 import V,W,B,os,prod,pd,np,read_summary,save_json,digest,clean,xy,jac,local,GPATH,component,relative,add_cross,ProcessPoolExecutor,get_context
from .stellar_compare_v213 import years,refit,GP
from .stellar_score_v213 import metrics,trend,conditioned
from .stellar_model_v213 import proxy,demean,PROX
from pathlib import Path
def matched(g,tab,link):
    gr=g.group.map(tab[link])
    return gr.notna().groupby(g.sid).transform('all')&(gr.groupby(g.sid).transform('nunique')==1)
def profile(g):
    z=g.drop_duplicates('sid')
    return dict(n=len(z),visits=len(g),nights=g.night.nunique(),groups=g.group.nunique(),blocks=g.origin.nunique(),
        runs=g[g.kind.eq('APO/r')].group.nunique(),late=g[~g.kind.eq('APO/r')].night.nunique(),
        joint=int(z['mode'].astype('string').str.startswith('joint',na=False).sum()),bins=[int(z.r.between(a,b,inclusive='left').sum()) for a,b in [(21,22),(22,23),(23,23.5)]])
def partition(n):
    note=TMP/(n+'.json')
    if note.exists():
        record=read_summary(note)
        assert record['fit']==FIT and all(digest(TMP/k)==v for k,v in record['parts'].items())
        return
    z=F.iloc[SETS[n]]
    results=[];pos=[]
    for k,g in z.groupby('component'):
        g=g.sort_values(['sid','observation_time']).reset_index(drop=True)
        j=jac(g)
        t=years(g.observation_time)
        c=j@(np.eye(2)*(2500+g[['sigma_east_mas','sigma_north_mas']].to_numpy()[:,None,:]**2))@j.transpose(0,2,1)
        truth=g[['dxe','dxn']].to_numpy()
        prior=j@g[GP].to_numpy().reshape(-1,2,5)
        cor,use,draw=component(g,MODEL,True)
        cor[:,0]+=relative(g,GAMMA,draw)
        v={'J':xy(g,'j'),'C':xy(g)}
        e={}
        for m in 'GAHU':
            table=GR if m!='U' else UNION
            h=table.reindex(g.group)
            v[m]=v['C']-h[[m+'x',m+'y']].to_numpy()-cor.sum(1)
            d=np.zeros_like(draw)
            good=h[m+'draw'].notna().to_numpy()
            if good.any():d[good]=np.stack(h[m+'draw'][good]).reshape(-1,48,2)
            e[m]=draw+d
        h=GR.reindex(g.group)
        gamma=relative(g,GAMMA,None)
        for alt,m in zip('XYZ','GAH'):
            v[alt]=v[m]+gamma-h[[m+'noGammax',m+'noGammay']].to_numpy()
        from .stellar_graph_v214 import direct_j
        v['N']=v['C']-h[['Gx','Gy']].to_numpy()
        v['R']=v['N']-direct_j(g)
        v['T']=v['R']-h[['GlocalJx','GlocalJy']].to_numpy()
        v['D']=v['G']+cor[:,1]+cor[:,2]
        v['L']=v['G']+cor[:,2]
        g[['hasD','hasL','hasM']]=use
        g['native']=g.Bg-g.Br
        g['ce']=np.nan
        g['colour']=np.nan
        for kind,i in g.groupby('kind').indices.items():
            s=MODEL[kind]['point']
            if s:g.loc[i,'colour']=proxy(g.iloc[i],s['colour'])
            elif kind=='Mosaic3/z':g.loc[i,'colour']=proxy(g.iloc[i],'rz')
            if s or kind=='Mosaic3/z':
                first,last=s['colour'] if s else 'rz'
                g.loc[i,'ce']=np.sqrt(g['v'+first].iloc[i].to_numpy()+g['v'+last].iloc[i].to_numpy())
        # Absolute residuals for withheld Gaia. Static populations use a same-band origin.
        pick=g.strict&(g['sample'].eq('test')|(g['sample'].isin(['held','QSO'])&(g.groupby(['sid','kind']).sid.transform('size')>=2)))
        if pick.any():
            b=g[pick]
            p=b['sample'].eq('test').to_numpy()
            h=b[['sid','sample','kind','night','group','origin','colour','ce','ze','zn','z','mag','r','sn','fwhm','chrom','hasD','hasL','hasM','nightfold','skyfold','newnight','redshift','pointlike']].copy()
            for m in 'CJDLGAH':
                a=v[m][pick].copy()
                a[p]-=truth[pick][p]
                a[~p]-=pd.DataFrame(a).groupby([b.sid.to_numpy(),b.kind.to_numpy()]).transform('mean').to_numpy()[~p]
                h[[m+'e',m+'n']]=local(b,a)
            pos.append(h)
        src=g.drop_duplicates('sid')
        idx=np.r_[src.index,len(g)]
        out=src[['sid','sample','origin','mode','zone','span_years','r','obs_gi','chrom','pointlike','px','mue','mun',
          'other_e','other_n','error_e','error_n','jsee','jsen','je','jn','strict','wide','drift','xiao_pm_e','xiao_pm_n','nsc_pm_e','nsc_pm_n']].reset_index(drop=True)
        gb=g.groupby('sid',sort=False)
        out[['Dfrac','Lfrac','Mfrac']]=gb[['hasD','hasL','hasM']].mean().to_numpy()
        out['span']=(gb.observation_time.max()-gb.observation_time.min()).to_numpy()/365.25
        out['colour']=gb.native.median().to_numpy()
        out['skyra']=gb.ra_deg.first().to_numpy()
        out['skydec']=gb.dec_deg.first().to_numpy()
        out['early']=gb.group.first().str.rsplit(':',n=1).str[0].to_numpy()
        out['late']=gb.night.last().to_numpy()
        out['bands']=gb.kind.agg(lambda s:','.join(sorted(set(s)))).to_numpy()
        out['nights']=gb.night.nunique().to_numpy()
        out['plotmag']=out.r.where(out['sample']!='held',gb.Br.median().to_numpy())
        out['cross']=(g.kind.eq('Mosaic3/z')&g.colour.notna()).groupby(g.sid).any().to_numpy()
        out['nocolour']=gb.colour.count().eq(0).to_numpy()
        out['direct']=out.Dfrac.gt(0)
        out['outside']=~(g.zone==3).groupby(g.sid).any().to_numpy()
        out['newnight']=gb.newnight.any().to_numpy()
        out['newgroup']=gb.newgroup.any().to_numpy()
        out['newcore']=(g.kind.isin(['DECam/g','DECam/r','DECam/i'])&g.newnight).groupby(g.sid).any().to_numpy()
        rec=[]
        for u,(lo,hi) in enumerate(zip(idx,idx[1:])):
            sl=slice(lo,hi)
            if hi-lo<2 or np.ptp(t[sl])==0:continue
            row=dict(row=u)
            a=truth[sl] if out['sample'].iat[u]=='test' else None
            for m in 'J'+('CDLGAHXYZTNR' if out.strict.iat[u] else '')+('U' if out.wide.iat[u] else ''):
                pm,r,se,aux,shared=refit(t[sl],v[m][sl],c[sl],prod.CTX[-1][k][0],a,e[m][sl] if m in e else None,prior[sl])
                for i,q in enumerate('en'):
                    row[m+q]=r[i]
                    row[m+'s'+q]=se[i]
                    row[m+'pm'+q]=pm[i]
                    if m in e:row[m+'common'+q]=shared[i]
                    if m=='J':row['aux'+q]=aux[i]
            rec.append(row)
        if rec:results.append(out.join(pd.DataFrame(rec).set_index('row'),how='inner'))
    if results:pd.concat(results,ignore_index=True).to_parquet(TMP/(n+'.parquet'),index=False)
    if pos:pd.concat(pos,ignore_index=True).to_parquet(TMP/(n+'.pos'),index=False)
    save_json(note,dict(fit=FIT,parts={p.name:digest(p) for p in [TMP/(n+'.parquet'),TMP/(n+'.pos')] if p.exists()}))

def intervals(y,se,labels,idx):
    ids,keys=pd.factorize(labels)
    if len(keys)<3:return None
    groups=list(pd.Series(np.arange(len(ids))).groupby(ids).indices.values())
    rng=np.random.default_rng(214)
    raw=[];paired=[]
    for _ in range(120):
        i=np.concatenate([groups[j] for j in rng.integers(len(groups),size=len(groups))])
        r=y[i]
        radial=np.linalg.norm(r,axis=2)
        m=np.median(r,axis=0)
        p=np.percentile(radial,68,axis=0)
        t=(radial>20).mean(0)
        valid=np.isfinite(se[i])&(se[i]>0)
        cov=(valid&(abs(r)<=se[i])).sum(0)/np.maximum(1,valid.sum(0))
        raw.append(np.column_stack((m,p,t,cov)))
        paired.append(np.column_stack((abs(m)-abs(m[idx]),p/p[idx]-1,t-t[idx],
                  abs(cov-.6827)-abs(cov[idx]-.6827))))
    return dict(groups=len(keys),interval=np.percentile(raw,[2.5,97.5],axis=0),
                paired=np.percentile(paired,[2.5,97.5],axis=0))

def stats(g,modes,boot=False):
    if len(g)<10:return dict(n=len(g))
    out=dict(n=len(g),origins=g.origin.nunique(),early=g.early.nunique(),late=g.late.nunique(),
        coverage=g[['Dfrac','Lfrac','Mfrac']].mean().to_numpy(),span=np.percentile(g.span,[16,50,84]))
    ys=[];errors=[]
    for m in modes:
        y=g[[m+'e',m+'n']].to_numpy()
        err=g[[m+'se',m+'sn']].to_numpy()
        if m=='J' and g['sample'].iat[0]!='held':err=np.hypot(g[['jsee','jsen']].to_numpy(),g[['auxe','auxn']].to_numpy())
        ext=g['sample'].iat[0] in ['HLC','GPS1+']
        if ext:y=y-g[['other_e','other_n']].to_numpy()
        def se(rho):
            if not ext:return err
            q=g[['error_e','error_n']].to_numpy()
            return np.sqrt(q*q+err*err-2*rho*q*err)
        b=metrics(y,se(0) if m in 'JGAHU' else None)
        if ext and m in 'JGAHU':b['rho05']=metrics(y,se(.5)).get('coverage')
        if m in 'GAHU':b['shared']=g[[m+'commone',m+'commonn']].median().to_numpy()
        b['conditional']=conditioned(y,g.colour.to_numpy(),g.r.to_numpy(),g.origin.to_numpy())
        z=pd.DataFrame(y).groupby(g.origin.to_numpy())
        a=z.median()[z.size()>=15].to_numpy()
        b['field']=np.sqrt(np.mean(np.sum(a*a,axis=1))) if len(a) else None
        b['cells']=len(a)
        if g['sample'].iat[0]=='test':
            raw=g[[m+'pme',m+'pmn']].to_numpy()-g[['mue','mun']].to_numpy()
            b['gaia']=metrics(raw)
            q=g.px.abs()<1
            if q.any():b['low']=metrics(raw[q])
        out[m]=b
        ys.append(y)
        errors.append(se(0))
    if boot:
        v=np.stack(ys,axis=1)
        out['order']=modes
        d=v-v[:,[modes.index('G') if 'G' in modes else modes.index('J')]]
        out['frame_delta']=np.median(d,axis=0)
        for key in ['origin','early','late','sid']:
            out['ci_'+key]=intervals(v,np.stack(errors,axis=1),g[key],modes.index('J'))
    return out
def block_interval(y,labels):
    # Block-resampling over entire vectors, with identical multiplicities for all models.
    support=list(pd.Series(np.arange(len(y))).groupby(np.asarray(labels)).indices.values())
    if len(support)<5:return None
    rng=np.random.default_rng(4214)
    trials=[np.median(y[np.concatenate([support[j] for j in rng.integers(len(support),size=len(support))])],axis=0) for _ in range(120)]
    return np.percentile(trials,[2.5,97.5],axis=0)

def summary(task):
    label,full=task
    g=TABLE[TABLE['sample'].eq(label)&TABLE[full]]
    modes='CJDLGAHXYZTNR' if full=='strict' else 'UJ'
    joint=g['mode'].astype('string').str.startswith('joint',na=False)&g.zone.eq(3)
    if label=='held':joint=g.bands.str.contains('APO/')&g.bands.str.contains('DECam|90Prime|Mosaic')&g.span.ge(1)
    main=g[joint]
    out=dict(all=stats(main,modes),modes={m:stats(t,modes) for m,t in g.groupby('mode')})
    for l,h in [(21,22),(22,23),(23,23.5)]:
        b=main[main.r.between(l,h,inclusive='left')]
        out[str(l)]=stats(b,modes,True)
        if label=='QSO':
            x=b[(b['mode']=='joint_multi_epoch')&b.xiao_pm_e.notna()&b.xiao_pm_n.notna()&b.nsc_pm_e.notna()&b.nsc_pm_n.notna()]
            if len(x)>10:
                out['strict'+str(l)]=stats(x,modes)
                for survey in ['xiao','nsc']:out['strict'+str(l)][survey]=metrics(x[[survey+'_pm_e',survey+'_pm_n']].to_numpy())
    if label in ['QSO','test','held','HLC','GPS1+']:
        out['trends']={}
        for name,z in [('joint',main),('noSD',g[~g.chrom]),('nsc',g[g['mode'].astype('string').str.startswith('nsc',na=False)])]:
            y=np.stack([z[[m+'e',m+'n']].to_numpy() for m in modes],axis=1)
            if label in ['HLC','GPS1+']:y-=z[['other_e','other_n']].to_numpy()[:,None,:]
            x=z.plotmag.to_numpy()
            rows=[]
            for left,right in zip(np.arange(15.,23.5,.5),np.arange(15.5,24.,.5)):
                ok=(x>=left)&(x<right)
                if ok.sum()<15:continue
                p=np.percentile(np.linalg.norm(y[ok],axis=2),68,axis=0)
                ci=block_interval(y[ok],z.origin.to_numpy()[ok])
                rows.append([np.median(x[ok]),ok.sum(),np.median(y[ok],axis=0),p,ci])
            out['trends'][name]=rows
    for k,q in [('newnight',g.newnight),('newgroup',g.newgroup),('newcore',g.newcore),('noSD',~g.chrom),('newD',~g.chrom&g.direct),('lostD',g.chrom&~g.direct),('noProxy',g.nocolour),('outsideNSC',g.outside&g['mode'].astype('string').str.startswith('nsc',na=False)),('cross',g.cross),('noGi',g.obs_gi.isna()),('short',g.span<10),('long',g.span>=10),('nsc',g['mode'].astype('string').str.startswith('nsc',na=False))]+[(k,g.bands.str.contains(k)) for k in ['DECam','Mosaic3','90Prime']]:
        out[k]=stats(g[q],modes)
    if full=='wide':
        out['without_drift']={tag:stats(b[~b.drift],modes) for tag,b in [('all',main)]+[
            (str(l),main[main.r.between(l,h,inclusive='left')]) for l,h in [(21,22),(22,23),(23,23.5)]]}
    if full=='strict':
        out['band']={}
        out['NSC_band']={}
        nsc=g[g['mode'].astype('string').str.startswith('nsc',na=False)]
        for k in PROX:
            a=main[main.bands.str.split(',').map(lambda b:k in b)]
            out['band'][k]=stats(a,'JNRDLGAH')
            out['NSC_band'][k]=stats(nsc[nsc.bands.str.contains(k,regex=False)],'JGAH')
        if len(main)>15:
            v=np.stack([main[[m+'e',m+'n']].to_numpy() for m in 'JGAHXYZ'],axis=1)
            if label in ['HLC','GPS1+']:v-=main[['other_e','other_n']].to_numpy()[:,None,:]
            idx=pd.Series(range(len(main))).groupby(main.origin.to_numpy()).indices
            out['fields']=[(len(i),np.median(v[i],axis=0)) for i in idx.values() if len(i)>=15]
            # Sky cells contain no source identifiers or individual astrometry.
            out['origins']=[[float(np.median(main.skyra.to_numpy()[i])),float(np.median(main.skydec.to_numpy()[i])),len(i),np.median(v[i],axis=0)]
                            for i in idx.values() if len(i)>=15]
            delta=v[:,[2,3,5,6]]-v[:,[1,1,4,4]]
            out['frame_ci']=block_interval(delta,main.origin)
            out['AG']=metrics(v[:,2]-v[:,1])
            out['HG']=metrics(v[:,3]-v[:,1])
            out['YX']=metrics(v[:,5]-v[:,4])
            out['ZX']=metrics(v[:,6]-v[:,4])
    if label=='QSO':
        out['official']={}
        for tag,z in [('joint',main[main['mode'].eq('joint_multi_epoch')]),('nsc',g[g['mode'].astype('string').str.startswith('nsc',na=False)]),('two',main[~main['mode'].eq('joint_multi_epoch')])]:
            for survey in (['nsc'] if tag!='joint' else ['xiao','nsc']):
                cols=[survey+'_pm_e',survey+'_pm_n']
                a=z.dropna(subset=cols)
                for lo,hi in [(21,22),(22,23),(23,23.5)]:
                    b=a[a.r.between(lo,hi,inclusive='left')]
                    m=stats(b,'JGAH' if full=='strict' else 'JU')
                    if len(b)>=10:m[survey]=metrics(b[cols].to_numpy())
                    out['official'][tag+'_'+survey+'_'+str(lo)]=m
    return label+'_'+full,out

def angles(k):
    data=POS[POS.kind==k]
    result={}
    for label,q in data.groupby('sample'):
        g=q[q.colour.notna()&np.isfinite(q.z)&q.z.gt(.005)].copy()
        if len(g)<30:
            result[label]=dict(n=len(g),available=len(q))
            continue
        c=g.colour.to_numpy()
        z=g[['ze','zn']].to_numpy()
        unit=z/g.z.to_numpy()[:,None]
        v=z*(c-np.median(c))[:,None]
        if label!='test':
            v-=pd.DataFrame(v).groupby(g.sid.to_numpy()).transform('mean').to_numpy()
        y=g[[m+b for m in 'CJDLGAH' for b in 'en']].to_numpy()
        d=demean(np.c_[v,y],[pd.factorize(g.group)[0]],np.ones(len(g)))
        t=d[:,:2];u=np.c_[-t[:,1],t[:,0]]
        def score(sel):
            r=d[sel,2:].reshape(-1,7,2).clip(-180,180)
            denom=(t[sel]**2).sum()
            if denom<1e-6 or len(r)<25:return {'n':len(r)}
            return dict(n=len(r),slope=np.stack([np.einsum('nki,ni->k',r,b[sel])/denom for b in [t,u]],axis=1),
                    p68=np.percentile(np.linalg.norm(y[sel].reshape(-1,7,2),axis=2),68,axis=0))
        a=score(np.ones(len(g),bool))
        spec=MODEL[k]['point']
        if spec:
            l,h=spec['domain']
            a['out_domain']=score((c<l)|(c>h))
            a['in_domain']=score((c>=l)&(c<=h))
        a['precise']=score(g.ce.lt(.05).to_numpy())
        a['noisy']=score(g.ce.ge(.10).to_numpy())
        a['noSD']=score(~g.chrom.to_numpy(dtype=bool))
        a['newD']=score((~g.chrom&g.hasD).to_numpy(dtype=bool))
        a.update(available=len(q),nights=g.night.nunique(),sources=g.sid.nunique(),groups=g.group.nunique(),
            night=score(g.nightfold.eq(0).to_numpy()),sky=score(g.skyfold.eq(0).to_numpy()),newnight=score(g.newnight.to_numpy()),
            faint=score(g.r.ge(21).to_numpy()),redshift=score(g.redshift.ge(2).to_numpy()),point=score(g.pointlike.to_numpy()))
        # Residual conditions within actual group after partialling out the DCR vector.
        # Same-band centering removes persistent galaxy offsets, so L/M below are
        # interpretable as absolute static slopes only for the Gaia test population.
        finite=np.isfinite(c+g.mag.to_numpy()+g.r.to_numpy())
        if finite.sum()>=60:
            des=np.c_[c,g.mag.to_numpy(),g.r.to_numpy(),v,y][finite]
            des=demean(des,[pd.factorize(g.group.to_numpy()[finite])[0]],np.ones(len(des)))
            for j,name in [(1,'band_fit'),(2,'r_fit')]:
                cols=des[:,[0,j,3,4]]
                cond=np.linalg.cond(cols)
                if cond<1000:
                    a[name]=dict(n=len(cols),condition=cond,slopes=np.linalg.lstsq(cols,np.clip(des[:,5:],-180,180),rcond=None)[0])
        Y=y.reshape(-1,7,2)
        Yc=d[:,2:].reshape(-1,7,2)
        p=np.column_stack([np.einsum('nki,ni->nk',s,w) for s in [Y,Yc] for w in [unit,np.c_[-unit[:,1],unit[:,0]]]]+[d[:,2:]])
        for name,values in [('colour',c),('airmass',np.sqrt(1+g.z**2)),('angle',np.degrees(np.arctan2(z[:,0],z[:,1]))),
              ('mag',g.mag),('r',g.r),('sn',g.sn),('seeing',g.fwhm)]:
            x=np.asarray(values)
            if np.isfinite(x).sum()>50:a[name]=trend(x,p,np.unique(np.percentile(x[np.isfinite(x)],np.linspace(1,99,10))))
        result[label]=a
    return k,result
def distribution():
    a=pd.read_parquet(GPATH,columns='sample nightfold skyfold kind sid mag z ze zn Bu Bg Br Bi Bz BY vr vz'.split(),
                      filters=[('sample','in',['train','ref'])])
    add_cross(a)
    a=a[(a.skyfold!=0)&(a.nightfold!=0)]
    hist={}
    for (k,label),g in a.groupby(['kind','sample']):
        family='point' if label=='train' else 'galaxy'
        spec=MODEL[k][family]
        if spec is None:
            if family=='point' and MODEL[k]['tests']:spec=MODEL[k]['tests'][0]['s']
            else:continue
        c=proxy(g,spec['colour'])
        ok=np.isfinite(c+g.ze+g.zn+g.mag)&(abs(c)<5)&(g.mag>12)&(g.mag<27)
        bins=np.linspace(*spec['domain'],24)
        hist[k+'_'+family]=[bins,np.histogram(c[ok],bins)[0],int(ok.sum())]
    return hist

def stability(table):
    """Compare the longest-running component before and after refinement, outcome blind."""
    evidence=V/'fast_private_piece_U_0.parquet'
    it=V/'converged_fast_private_piece_U_0.npz'
    if not evidence.exists() or not it.exists():return dict(),[]
    original=read_summary(evidence.with_suffix('.json'))
    assert digest(evidence)==original['sha']
    assert original['sign'][:2]==read_summary(V/'U.json')['sign'][:2]
    old=pd.read_parquet(evidence)
    group=old.index
    current=table.loc[group,['Ux','Uy']].to_numpy()
    with np.load(it,allow_pickle=False) as f:
        assert f['signature'].tolist()==read_summary(V/'U.json')['sign']
        recent=f['offsets']
        step=int(f['step'])
    delta=abs(current-old[['Ux','Uy']].to_numpy()).max(1)
    late=abs(current-recent).max(1)
    assert np.isfinite(delta+late).all()
    flags=(delta>1)|(late>.1)
    if flags.sum()>len(group)*.01:raise ArithmeticError('unstable union component')
    pct=[50,95,99,100]
    return dict(n=len(group),step=step,change=np.percentile(delta,pct),last=np.percentile(late,pct),
                flagged=flags.sum(),power=table.loc[group[flags],'Upower'].to_numpy(),
                effective=table.loc[group[flags],'Ueff'].to_numpy()),group[flags]

def run():
    global F,GR,UNION,MODEL,GAMMA,SETS,TMP,POS,TABLE,FIT
    import inspect
    assert os.environ['SLURM_JOB_ID']
    ker.ND=48
    prod.setup(B)
    cfg=read_summary(V/'terms.json')
    MODEL=cfg['terms'];GAMMA=cfg['gamma']
    hist=distribution()
    def frame(label):
        f=V/('private_'+label+'.parquet')
        rec=read_summary(V/(label+'.json'))
        assert digest(f)==rec['sha'] and rec['sign'][:2]==[digest(V/'private_join.parquet'),digest(V/'terms.json')]
        return pd.read_parquet(f)
    GR=frame('GAH')
    UNION=frame('U')
    numeric,flagged=stability(UNION)
    original=pd.read_parquet(GPATH,columns=['physical_id','gid','group','night','sample'])
    train=original[original['sample'].isin(['ref','train','anchor'])]
    fields=('group sid night ra_deg dec_deg origin sample kind component prole gi0 physical_id detection_id gid '
            'a0 a1 a2 a3 cx cy jx jy dxe dxn mag z ze zn obs_gi observation_time r '
            'sigma_east_mas sigma_north_mas chrom sn fwhm nightfold skyfold redshift pointlike '
            'mode zone span_years px mue mun other_e other_n error_e error_n jsee jsen je jn '
            'xiao_pm_e xiao_pm_n nsc_pm_e nsc_pm_n').split()+GP
    fields+=[p+b for p in ['B','v'] for b in ['u','g','r','i','z','Y','VR']]
    F=pd.read_parquet(V/'private_join.parquet',columns=fields,filters=[('sample','in',['test','held','QSO','HLC','GPS1+','NSConly','noSDSS','other'])])
    print('joined targets',len(F),flush=True)
    add_cross(F)
    F['newnight']=~F.night.isin(train.night)
    F['newgroup']=~F.group.isin(train.group)
    F['unseen']=~F.physical_id.isin(original.physical_id)&~F.gid.fillna('').isin(original.gid.dropna()[lambda x:x!=''])
    F['strict']=matched(F,GR,'conn')
    F['wide']=matched(F,UNION,'link')
    F['drift']=F.group.isin(flagged).groupby(F.sid).transform('any')
    signature={k:hashlib.sha256(pd.util.hash_pandas_object(g[['physical_id','group','detection_id','strict','wide','unseen']],index=False).values.tobytes()).hexdigest() for k,g in F.groupby('sample')}
    del original,train
    flow={}
    for k,b in F.groupby('sample'):
        fresh=b[b.unseen]
        a=fresh[fresh.strict]
        flow[k]=dict(drift=int(fresh.loc[fresh.wide&fresh.drift,'sid'].nunique()),pool=profile(b),fresh=profile(fresh),strict=profile(a),wide=profile(fresh[fresh.wide]),
                    newnight=profile(a[a.newnight]),newgroup=profile(a[a.newgroup]),
                    no_group=int(fresh.loc[~fresh.group.isin(GR.index),'sid'].nunique()))
    lock=clean(dict(numeric=numeric,identity=signature,flow=flow,protocol=digest(Path('docs/protocol_v214.md')),
            model=digest(V/'terms.json'),code=digest(Path(__file__)),GAH=digest(V/'GAH.json'),union=digest(V/'U.json')))
    p=V/'lock.json'
    if p.exists():assert read_summary(p)==lock
    else:save_json(p,lock)
    print('locked',digest(p),flow['HLC'],flush=True)
    F=F[F.unseen&(F.strict|F.wide)]
    cover={}
    for (k,label),q in F.groupby(['kind','sample']):
        d={}
        for lo,hi in [(15,21),(21,22),(22,23),(23,23.5)]:
            h=q[q.r.between(lo,hi,inclusive='left')]
            if not len(h):continue
            _,use,_=component(h,MODEL)
            d[str(lo)]=[len(h),h.sid.nunique(),h.night.nunique(),*use.sum(0),int((use[:,0]&~h.chrom).sum()),int((~use[:,0]&h.chrom).sum())]
        cover[k+'_'+label]=d
    print('covered',len(F),flush=True)
    # Keep every source in one worker. Limit concurrent 48-draw slabs on dense scans.
    SETS={}
    sid=F.sid.to_numpy()
    for name,i in F.groupby('origin').indices.items():
        budget=48000
        ns=max(1,int(np.ceil(len(i)/budget)))
        for j,x in enumerate(pd.Series(sid[i]).groupby(sid[i]%ns).indices.values()):
            SETS[name+'_'+str(j)]=i[x]
    FIT=hashlib.sha256((digest(p)+inspect.getsource(partition)+inspect.getsource(refit)).encode()).hexdigest()
    TMP=V/('private_check_'+FIT[:16])
    TMP.mkdir(exist_ok=True)
    if len(SETS):
        assert pd.DataFrame(dict(sid=F.sid,origin=F.origin)).groupby('sid').origin.nunique().max()==1
        with ProcessPoolExecutor(64,mp_context=get_context('fork')) as pool:
            for i,_ in enumerate(pool.map(partition,sorted(SETS,key=lambda k:-len(SETS[k])))):
                if i%10==0:print('fit',i,len(SETS),flush=True)
        TABLE=pd.concat([pd.read_parquet(p) for p in sorted(TMP.glob('*.parquet'))],ignore_index=True)
        assert TABLE.sid.is_unique
        a=TABLE.dropna(subset=['je','jn'])
        discrepancy=np.hypot(a.Jpme-a.je,a.Jpmn-a.jn)/np.maximum(1,np.hypot(a.je,a.jn))
        print(len(a),discrepancy.max(),flush=True)
        assert discrepancy.max()<1e-4
        POS=pd.concat([pd.read_parquet(p) for p in sorted(TMP.glob('*.pos'))],ignore_index=True)
        with ProcessPoolExecutor(14,mp_context=get_context('fork')) as pool:
            positions=dict(pool.map(angles,PROX))
            results=dict(pool.map(summary,[(k,scope) for k in ['test','held','QSO','HLC','GPS1+'] for scope in ['strict','wide']]))
        access={}
        for label in ['NSConly','noSDSS','QSO','test','held','HLC','GPS1+']:
            for tag in ['strict','wide']:
                w=TABLE[TABLE['sample'].eq(label)&TABLE[tag]]
                y=w[w['mode'].astype('string').str.startswith('nsc',na=False)]
                for mode,g in [('all',w),('nsc',y),('nonJ',w[~w.chrom])]:
                    access[label+'_'+tag+'_'+mode]=dict(n=len(g),unknown=g.r.isna().sum(),direct=g.direct.sum(),cross=g.cross.sum(),no_colour=g.nocolour.sum(),noJ_withD=(~g.chrom&g.direct).sum(),M=g.Mfrac.gt(0).sum(),L=g.Lfrac.gt(0).sum())
        save_json(V/'science.json',clean(dict(hist=hist,access=access,lock=digest(V/'lock.json'),max_diff=discrepancy.max(),n=len(a),results=results,
              positions=positions,coverage=cover)))
if __name__=='__main__':run()
