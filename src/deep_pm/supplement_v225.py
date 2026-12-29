"""Independent readout of frozen pairs. All signed common terms are combined before squaring."""
from .score_v225 import *
from .stellar_groups_v219 import _cluster_sample
from .stellar_cluster_v216 import RATIO
from .cluster_v224 import weights_by
from .selection_v225 import slope
from .fields_v224 import caps
def collect():
    stamp=read_summary(D/'public/score.json')
    assert digest(D/'fits.json')==stamp['fits']
    paths=read_summary(D/'fits.json')
    s=[];v=[];d=[]
    for name,meta in paths.items():
        q=D/'fit'/name
        for k,sha in meta.items():assert digest(q.with_suffix('.'+k))==sha
        s.append(pd.read_parquet(q.with_suffix('.pm')))
        v.append(pd.read_parquet(q.with_suffix('.vis')))
        d.append(np.load(q.with_suffix('.npy')))
    s=pd.concat(s,ignore_index=True)
    v=pd.concat(v,ignore_index=True)
    assert s.physical_id.is_unique and v.detection_id.is_unique and len(s)==stamp['n']
    assert np.array_equal(s.sid,v.sid.drop_duplicates())
    s['applied']=s.sid.isin(v.sid[v.applied])
    s['local']=s.sid.isin(v.sid[v.sd & (np.hypot(v.te,v.tn)>1.e-5)])
    s['is_i']=s.sid.isin(v.sid[v.applied & v.kind.eq('DECam/i')])
    return s,v,np.concatenate(d)
def pm(s,m):
    return s[[m+'E',m+'N']].to_numpy(float)
def med(v):return np.median(v,axis=0)
def metrics(f,lab):
    y=pm(f,lab)
    q=np.linalg.norm(y,axis=1)
    s=f[['r','obs_gi']].copy()
    s[['pm_e','pm_n']]=y
    a=slope(s)
    r=dict(n=len(f),med=med(y),nmad=1.4826*med(abs(y-med(y))),p68=np.quantile(q,.68),tail=(q>20).mean(),slope=a[0] if a is not None else None,
           delta=med(y-pm(f,'A')),d90=np.quantile(abs(y-pm(f,'A')),.9,axis=0))
    if lab in FOUR:
        e=np.sqrt(f[[lab+'ve',lab+'vn']].values)
        r['coverage']=[(abs(y)<=z*e).mean(0) for z in [1,2]]
        r['err']=med(e)
        r['reweight']=np.quantile(f[lab+'weight'],[.5,.9])
        r['nonlinear']=med(abs(y-pm(f,'A')-pm(f,lab+'fixed')))
        r['ivw']=np.average(y,axis=0,weights=1/(e**2).sum(1))
    a=pd.DataFrame(y).groupby(f.cell.to_numpy()).agg(['median','size'])
    cells=a[a[(0,'size')]>=10].xs('median',axis=1,level=1).to_numpy()
    r.update(cells=len(cells),rms=np.sqrt((cells**2).sum()/len(cells)) if len(cells) else None)
    return r
def vector(x,n):
    return np.array([*x['med'],*(x['slope'] if x['slope'] is not None else [np.nan]*2),x['p68'],x['tail'],x['rms'] if x['rms'] is not None else np.nan,*x['nmad']])
def stat(f,full=False):
    labs=BASE+(HIST if f.rawE.notna().all() else [])
    r={k:metrics(f,k) for k in labs}
    r['support']=[len(f),f.applied.sum(),f.local.sum(),f.is_i.sum(),f.origin.nunique()]
    x=np.array([vector(r[k],len(f)) for k in FOUR])
    r['effects']=contrasts(x)
    r['interaction_med']=med(pm(f,'D')-pm(f,'B')-pm(f,'C')+pm(f,'A'))
    r['additivity']=abs(pm(f,'Dfixed')-pm(f,'Bfixed')-pm(f,'Cfixed')).max()
    return r
def contrasts(x):
    a,b,c,d=x
    return np.array([b-a,c-a,d-c,d-b,d-b-c+a,d-a])
def interval(f,v):
    # Delete whole connected visit memberships for a physical group, never split a trajectory.
    z=v[v.sid.isin(f.sid)]
    def calc(q):
        out=[]
        cells=pd.factorize(q.cell)[0]
        count=np.bincount(cells)
        for k in FOUR:
            y=pm(q,k)
            d=np.linalg.norm(y,axis=1)
            a=q[['r','obs_gi']].copy()
            a[['pm_e','pm_n']]=y
            m=slope(a)
            rms=[np.sum(med(y[cells==i])**2) for i in np.flatnonzero(count>=10)]
            out.append([*med(y),*(m[0] if m is not None else [np.nan]*2),np.quantile(d,.68),(d>20).mean(),np.sqrt(np.mean(rms)) if rms else np.nan,*med(abs(y-med(y)))*1.4826])
        x=np.asarray(out)
        return np.vstack([x,contrasts(x)])
    anchor=calc(f)
    out={}
    errs=[]
    for by,a in [('sky',f[['sid','cell']].rename(columns={'cell':'key'})),('scan',z[z.sd].rename(columns={'group':'key'})),
                 ('exp',z[~z.sd].rename(columns={'group':'key'})),('night',z[~z.sd].rename(columns={'night':'key'}))]:
        b=a[['sid','key']].drop_duplicates().copy()
        b['block']=pd.factorize(b.key)[0]%32
        w=b.groupby('key').size().values.astype(float)
        neff=w.sum()**2/(w@w)
        vals=[calc(q) for _,h in b.groupby('block') if len(q:=f[~f.sid.isin(h.sid)])>=10]
        se=np.std(vals,0)*np.sqrt(len(vals)-1) if len(vals)>1 else None
        out[by]=dict(groups=len(w),blocks=len(vals),effective=neff,max_share=w.max()/w.sum(),se=se)
        if se is not None:errs.append(se)
    e=np.max(errs,0) if errs else np.full_like(anchor,np.nan)
    out.update(estimate=anchor,half95=1.96*e,simultaneous=2.498*e)
    return out
def cluster(f,v,sync):
    g=pd.read_parquet(B/'v2.23/private_cluster_check.parquet')
    cl=f[f.use.eq('cluster')].copy()
    g=g.set_index('physical_id').loc[cl.physical_id].reset_index()
    for h in ['on','faint','stratum','competition']:
        if h in g:cl[h]=g[h].values
    meta=pd.read_parquet(B/'v2.16/new/private_cluster.parquet').set_index('physical_id').loc[cl.physical_id]
    cl['cmd']=meta.cmd_mag.values
    assert np.array_equal(cl.on,meta.cmd_R.between(.075,.21,inclusive='left'))
    assert np.array_equal(cl.faint,cl.cmd>=21)
    assert cl.groupby(['on','faint']).size().tolist()==[29,60,819,701]
    maxdiff=abs(pm(cl,'A')-g[['pm_e','pm_n']].values).max()
    def summary(x):
        if x is None:return None
        a,b,c=x
        W=np.array([b,c,c-b])
        out=dict(n=len(a),neff=1/(W*W).sum(1))
        for k in BASE+HIST+['early10','early16','earlyMinus']:
            out[k]=W@pm(a,k)
            if k in FOUR:
                u=a[[k+'ue',k+'un']].values
                com=np.einsum('an,ndi->adi',W,sync[a.index,FOUR.index(k)])
                out[k+'ind']=np.sqrt(W**2@u)
                out[k+'common']=com.std(1,ddof=1)
                out[k+'total']=np.sqrt(W**2@u+com.var(1,ddof=1))
        return out
    out=dict(distance=maxdiff)
    for tag,q in [('all',cl),('multi',cl[cl['mode'].eq('joint_multi_epoch')]),('hq',cl[cl.passes.eq(127)]),('off',cl[~cl.on].assign(on=True))]:
        out[tag]={}
        for m in ['raw','matched','background']:
            for ratio in ([.5,1,1.5] if m=='background' else [1]):
                out[tag][m+str(ratio)]=summary(_cluster_sample(q,m,ratio*RATIO))
    a,b,c=_cluster_sample(cl,'matched')
    weights=np.array([b,c,c-b])
    s=v[v.sid.isin(a.sid)].copy()
    idx=a.set_index('sid').index.get_indexer(s.sid)
    out['bands']={}
    for band,h in s.groupby('kind'):
        z=s.kind==band
        H=h[['hee','hen','hne','hnn']].values.reshape(-1,2,2)
        out['bands'][band]=[len(h),h.applied.sum(),weights[:,idx[z]]@(-vec(H,h[['me','mn']].values)),
             weights[:,idx[z]]@(-vec(H,h[['te','tn']].values)),weights[:,idx[z]]@H.reshape(-1,4)]
    out['dark16']=c@(pm(a,'early16')-pm(a,'A'))
    out['darkMinus']=c@(pm(a,'earlyMinus')-pm(a,'A'))
    out['support']=[[k,len(x),x.applied.sum(),x.passes.eq(127).sum()] for k,x in a.groupby(np.floor(a.cmd*2)/2)]
    a=a.copy()
    a['colour']=np.floor(a.obs_gi/.5)
    a['scan']=a.sid.map(s[s.sd].groupby('sid').group.first())
    a['seeing']=np.floor(a.sid.map(s.groupby('sid').fwhm.median())*2)
    axes=['stratum','scan','colour','seeing']
    out['matched']=[summary(weights_by(a,axes[:n])) for n in range(1,5)]
    rng=np.random.default_rng(225)
    grp=list(a.groupby(['faint','stratum']).indices.values())
    y=np.column_stack([pm(a,k) for k in FOUR])
    boot=[]
    for _ in range(512):
        u=np.concatenate([rng.choice(x,len(x)) for x in grp])
        boot.append(weights[:,u]@y[u])
    out['conditional95']=np.quantile(boot,[.025,.975],0)
    out['change95']=np.quantile(np.array(boot)[:,:,6:]-np.array(boot)[:,:,:2],[.025,.975],0)
    return out

def profiles(f,v):
    out={'bands':{},'scan':{},'placebo':{}}
    # subtract per-track early residual, reference APOr position as gauge
    t=v[v.sd].groupby('sid')[['re','rn']].mean()
    a=v[~v.sd].copy()
    a[['pe','pn']]=a[['re','rn']].values-t.reindex(a.sid).values
    for (role,b),h in a.groupby(['use','kind']):
        if b not in BANDS:continue
        row=[]
        for lo,z in h.groupby(np.floor(h.r*2)/2):
            if not 16<=lo<23.5:continue
            H=z[['hee','hen','hne','hnn']].values.reshape(-1,2,2)
            w=z[['me','mn']].values
            val=z[['pe','pn']].values
            m=pd.DataFrame(np.column_stack([val,val-w,-vec(H,w)])).groupby(z.sid.values)
            y=m.mean().values
            row.append([lo,len(y),len(z),z.applied.sum(),z.jm.sum(),med(y[:,:4]),
                 1.4826*med(abs(y[:,:4]-med(y[:,:4])))/np.sqrt(len(y)),med(m.sum().values[:,4:]),z.group.nunique(),z.night.nunique()])
        out['bands'][role+'/'+b]=row
    for role,x in v[v.sd].groupby('use'):
        h=x.dropna(subset=['along']).copy()
        h=h[h.neff>=5]
        if not len(h):continue
        # Coarsened scan-normalised bins; physical group identities stay private
        for col in ('along','across'):
            values=h.groupby('group')[col]
            p=(h[col]-values.transform('mean'))/values.transform('std').replace(0,np.nan)
            r=[]
            for j,g in h.groupby(np.floor(p*2)):
                if len(g)<10 or abs(j)>6:continue
                y=g[['re','rn']].values
                z=g[['te','tn']].values
                u=g[['se','sn']].values
                r.append([j*.5+.25,len(g),g.group.nunique(),med(y),med(z),med(u),med(y-z),med(y-z-u),med(g.dmax)])
            out['scan'][role+'/'+col]=r
        out['placebo'][role]=[len(h),h.group.nunique(),med(h.neff),med(h.se_noise),med(h.dmax),med(abs(h[['injE','injN']].values))]
    return out

def run():
    f,v,sync=collect()
    print('verified',len(f),len(v),flush=True)
    cl=cluster(f,v,sync)
    print('cluster',cl['distance'],cl['all']['matched1']['A'],cl['all']['matched1']['D'],flush=True)
    save_json(D/'public/cluster.json',clean(cl))
    out={}
    for tag,g in f.groupby('use'):
        if tag=='cluster':continue
        for label,z in [('total',g),('21',g[g.r.between(21,22,inclusive='left')]),('22',g[g.r.between(22,23,inclusive='left')])]:
            if len(z)<10:continue
            rec=stat(z)
            if tag in ('validate','gaia','development','HLC','GPS1+'):
                rec['strata']={}
                for sub,x in [('hq',z[z.passes.eq(127)]),('action',z[z.applied]),('i',z[z.is_i]),('fallback',z[~z.applied])]+[('fold'+str(k),t) for k,t in z.groupby('sector')]:
                    if len(x)>=10:rec['strata'][sub]=stat(x)
                if tag=='validate':print(tag,label,len(z),rec['A']['med'],rec['D']['med'],flush=True)
            out[tag+'/'+label]=rec
    save_json(D/'public/evaluate.json',clean(out))
    save_json(D/'public/bands.json',clean(profiles(f,v)))
    checks={}
    for tag,z in f[f.use.isin(['cluster','gaia'])].groupby('use'):
        grads=(z.ra_deg.to_numpy()%1-.5)*8
        obs=pm(z,'gradient')-pm(z,'D')
        checks[tag]=dict(n=len(z),plus=med((pm(z,'plus')-pm(z,'D'))/5),minus=med((pm(z,'minus')-pm(z,'D'))/(-5)),
            grad=(grads@obs)/(grads@grads)*[1,-1],p99=np.quantile(abs(obs-np.column_stack([grads,-grads])),.99,axis=0))
    save_json(D/'public/injection.json',clean(checks))
    args=[]
    for tag in ('validate','HLC','GPS1+','gaia','held'):
        g=f[f.use.eq(tag)]
        for label,z in [('all',g)] if tag=='gaia' else [(str(i),g[g.r.between(i,i+1,inclusive='left')]) for i in (21,22)]:
            if len(z)>=10:args.append((tag+'/'+label,z))
            if tag=='validate' and z.passes.eq(127).sum()>=10:args.append((tag+'/'+label+'hq',z[z.passes.eq(127)]))
    with ProcessPoolExecutor(min(len(args),int(os.environ['NCPU'])),mp_context=get_context('fork')) as pool:
        future={k:pool.submit(interval,q,v.loc[v.sid.isin(q.sid),['sid','group','night','sd']]) for k,q in args}
        save_json(D/'public/interval.json',clean({k:u.result() for k,u in future.items()}))
    print('interval finished',flush=True)
    with db224() as db:
        h=db.sql(f"""select ra_deg,dec_deg,pm_e,pm_n,ve,vn,ind_e,ind_n,run,night,dominant_group,draw,high_quality,r
        from read_parquet('{A}/private_index.parquet') where primary_sample and r>=21 and r<23 and spec and confirmed and not trained""").df()
    save_json(D/'public/fields.json',clean(caps(h,'historical')))
if __name__=='__main__':run()
