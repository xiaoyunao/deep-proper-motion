"""Independent paired summaries from signed tracks only, with no positional tuning."""
from .stellar_design_v216 import D,OUT,O,B,BASE,os,pd,np,digest,read_summary,save_json,Path
from .stellar_network_v215 import ProcessPoolExecutor,get_context,clean
from . import stellar_metrics_v216 as metrics, stellar_spatial_v216 as spatial
from . import stellar_cluster_v216 as cluster, stellar_variance_v216 as var
import sys

def stats(x):
    return dict(med=np.median(x,axis=0),p=np.percentile(np.linalg.norm(x,axis=1),[68,95]))
def mechanism(g,detail=False):
    if not len(g):return {'n':0}
    s,n,ds,dn,d=[np.stack(g[k]) for k in ['s0','n0','spred','npred','delta']]
    p=ds+dn
    def beta(x,y):
        return [(np.linalg.lstsq(np.c_[a,np.ones(len(a))],b,rcond=None)[0] if len(a)>5 else None)
                for a,b in zip(x.T,y.T)]
    out=dict(n=len(g),early=stats(s),late=stats(n),total=stats(d),early_error=stats(s-ds),
             late_error=stats(n-dn),combined_error=stats(d-p),interaction=stats(d-s-n),
             slope_intercept=beta(p,d),direct_more=(np.linalg.norm(s,axis=1)>np.linalg.norm(n,axis=1)).mean())
    if not detail:return out
    q=g.s10.notna()
    if q.any():
        out['gauge']={a:stats(np.stack(g.loc[q,k])-b[q]) for a,k,b in [('early','s10',s),('late','n10',n),('total','l10',d)]}
        out['gauge']['n']=int(q.sum())
    y=g[['Je','Jn']].to_numpy()
    out['arms']={}
    for name,t in zip(['A0','A1','A2','A3'],[y,y+s,y+n,y+d]):
        z=g[['origin']].assign(e=t[:,0],n=t[:,1]).groupby('origin')
        a=z.median()[z.size()>=15]
        out['arms'][name]=dict(**stats(t),rms=np.sqrt((a*a).sum(1).mean()),blocks=len(a))
    rng=np.random.default_rng(216)
    for k in ['origin','early','late']:
        ids=list(g.groupby(k).indices.values())
        if len(ids)<5:continue
        def measure(j):
            return np.r_[np.percentile(np.linalg.norm(y[j,None,:]+np.stack([np.zeros_like(d[j]),s[j],n[j],d[j]],axis=1),axis=2),68,axis=0),
                np.percentile(np.linalg.norm(d[j]-p[j],axis=1),68)]
        values=np.array([measure(np.concatenate([ids[i] for i in rng.integers(len(ids),size=len(ids))])) for _ in range(200)])
        out[k]=dict(groups=len(ids),p68_ci=np.percentile(values,[2.5,97.5],axis=0),
                    delta_ci=np.percentile(values[:,1:4]-values[:,0,None],[2.5,97.5],axis=0))
    return out

def primary(a):
    return a[a.joint & ((a.zone.eq(3)&a['mode'].astype('string').str.startswith('joint',na=False))|
                        (a['sample'].eq('held')&a.span.ge(1)))]

def p0(f):
    t=primary(f)
    result={'all':mechanism(t,True)}
    for title,h in t.groupby('sample'):
        result[title]=mechanism(h,True)
        if title=='QSO':
            for low in (21,22,23):result[str(low)]=mechanism(h[h.r.between(low,min(23.5,low+1),inclusive='left')],True)
    z=np.stack(t.Jsupport)[:,3]
    axes=dict(span=np.digitize(t.span,[10,15,20]),band=t.dom,weak=t.weak,edge=np.digitize(t.edge,[.05,.15,.3]),
              lever=np.digitize(z,[.4,.6,.8]))
    for key,v in axes.items():result[key]={str(n):mechanism(g) for n,g in t.groupby(v) if len(g)>=10}
    b=np.linspace(-6,6,97)
    x=np.stack(t.delta)
    p=np.stack(t.spred)+np.stack(t.npred)
    result['density']=dict(edges=b,n=len(t),panels=[[np.histogram2d(a[:,i],c[:,i],bins=(b,b))[0] for i in [0,1]]
                                for a,c in [(p,x),(np.stack(t.s0),np.stack(t.n0))]])
    return result

def overlap(t):
    out={}
    for name,g in primary(t).groupby('sample'):
        out[name]={}
        for label,z in [('all',g),('early',g[g.run&~g.night]),('late',g[g.night&~g.run]),('both',g[g.indep]),('neither',g[~g.run&~g.night])]:
            out[name][label]=dict(n=len(z),sky=z.origin.nunique(),components=z.component.nunique(),local=z.conn.nunique(),
                  scans=z.early.nunique(),nights=z.late.nunique(),bins=np.histogram(z.r.dropna(),[21,22,23,23.5])[0],
                  camcols_new=z.camcol.sum(),exposures_new=z.exp.sum())
    return out

def do(task):
    label,stage=task
    out=D/f'{label}_{stage}.json'
    print('summary',label,stage,flush=True)
    b=DF[DF.triplet] if stage.endswith('3') else DF
    modes='JLGAH' if stage.endswith('3') else 'JL'
    if label=='metrics':x=metrics.run(b,modes,stage)
    elif label=='spatial':
        t=primary(b)
        if stage=='indep':t=t[t.indep]
        x=spatial.run(t,modes,stage)
    elif label=='variance':x=var.summarize(b,modes,stage)
    elif label=='early':x=p0(b)
    elif label=='overlap':x=overlap(b)
    elif label=='cluster':
        x=cluster.run(ALL,pd.read_parquet(OUT/'private_cluster.parquet'))
        out=D/'cluster.json'
    save_json(out,clean(x))
    print('saved',out.name,flush=True)
    return out.name,digest(out)

def run(stage):
    global DF,ALL
    assert os.getenv('SLURM_JOB_ID') and digest(B/'v2.12/release.json')==BASE
    path=D/('private_'+stage+'_fit.parquet')
    assert read_summary(D/(stage+'_fit.json'))['sha']==digest(path)
    ALL=pd.read_parquet(path)
    DF=ALL[ALL['sample'].ne('cluster')]
    tasks=[(m,stage) for m in ('overlap','variance','metrics','spatial')]
    if DF.triplet.any():tasks.extend([(m,stage+'3') for m in ('metrics','spatial')])
    if stage=='dev':tasks.append(('early',stage))
    else:
        tasks.append(('cluster',stage))
        if DF.indep.any():tasks.append(('spatial','indep'))
    os.environ['DPM_THREADS']='3'
    with ProcessPoolExecutor(5,mp_context=get_context('fork')) as pool:
        report=dict(pool.map(do,tasks))
    save_json(D/('summary_'+stage+'.json'),dict(products=report,code=digest(Path(__file__)),source=digest(path)))
if __name__=='__main__':run(sys.argv[1])
