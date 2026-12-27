"""Recompute each nonlinear contrast on the same omitted group."""
from .stellar_work_v221 import *
from . import stellar_stats_v220 as st, stellar_checks_v220 as chk
from .stellar_stats_v220 import env,counts,rnd,delete_center,band
import itertools

def factorial(a):
    j,s,n,t=a[:4]
    u,v=s-j,t-n
    w,x=n-j,t-s
    return np.stack([u,v,w,x,t-s-n+j,t-j,(u+v)/2,(w+x)/2])

def contrasts(x):
    return np.stack([x,x-x[0],x-x[3],abs(x)-abs(x[0])])
def joint(x,b):
    y=x[:,[0,1,2,6,7,8]].copy()
    y[:,:2]=abs(y[:,:2])
    y[:,2]=100*y[:,2]/y[b,2]
    y[:,4:]=abs(y[:,4:]-68.27)
    return y-y[b]
def paired(g,fn,errors=True):
    x=fn(np.arange(len(g)))
    out=dict(**counts(g),estimate=rnd(x),factorial=rnd(factorial(x)))
    if not errors:return out
    def summaries(a):
        q=dict(ci=contrasts(a),interaction=factorial(a),gain=100*(1-a[:,2]/a[0,2]))
        if a.shape[1]==len(st.tag):
            q.update(risk=joint(a,0),againstT=joint(a,3),early_gain=100*(1-a[:,13]/a[0,13]))
        return q
    z=summaries(x)
    out['delete']={}
    for col,v in zip(st.groups,st.splits(g)):
        if v.max()<4:continue
        b=[summaries(fn(np.flatnonzero(v!=i))) for i in range(v.max()+1)]
        out['delete'][col]={n:rnd(delete_center(z[n],[a[n] for a in b])) for n in z}
    if len(out['delete'])==3:
        for n in z:out[n]=rnd(env([h[n] for h in out['delete'].values()]))
    return out

def gate(p):
    a,b,c=p['test'],p['QSO21'],p['QSO22']
    h=[a.get('early_gain'),a.get('gain'),b.get('gain')]
    lower=[v[0,1] if v is not None else np.nan for v in h]
    risks=[q['againstT'][1,1,:4] if 'againstT' in q else np.full(4,np.nan) for q in (b,c)]
    return dict(lower=lower,risks=risks,start=bool(np.all(np.array(lower)>0) and np.all(np.array(risks)<=[.3,.3,3,.5])))

def part(task):
    name,i,test=task
    g=st.G.loc[i]
    x=st.X[i]
    out=st.pm(g,st.X,test)
    out['sigma']=rnd(np.median(np.sqrt(x[:,:,[2,4]]),0))
    out['support']=[int(a.sum()) for a in [g.T10app>0,g.T01app>0,(g.T10app>0)&(g.T01app>0),g.Tapp==g.visits,g.Tapp==0,g.Msd>0,g.Mns>0,g.strict]]
    out['applied']=(np.linalg.norm(x[:,:,:2]-x[:,:1,:2],axis=2)>1e-7).sum(0)
    if name.startswith('ordinary'):
        for k in ['estimate','factorial']:
            out[k][:,:10]=np.nan
        for k in ['delete','risk','gain','againstT']:out.pop(k,None)
        for k in ['ci','interaction']:
            if k in out:out[k][..., :10]=np.nan
    return name,out

def load_stage(stage):
    st.D=D
    st.C=C if stage in ('dev','eval') else FOUR
    st.factorial=factorial;st.pair=paired
    v=st.read(stage)
    direct=st.X[:,:,-2:]
    st.X=st.X[:,:,:-2]
    return v,direct

def science(stage):
    v,direct=load_stage(stage)
    chk.contrasts=contrasts
    G=st.G
    out=dict(order=st.C,metrics=st.tag,positions={},apertures={},pm={},controls={})
    if len(v):
        for b in ['APO/r']+BANDS:
            z=out['positions'][b]=st.positions(v,G.set_index('sid'),b)
            q=v[v.kind==b]
            z['changed']=[int((np.hypot(q[a+'e']-q.Je,q[a+'n']-q.Jn)>1.e-6).sum()) for a in st.C]
        t=G[G.role=='test']
        out['direct']=np.percentile(np.linalg.norm(direct[t.index],axis=2),68,axis=0)
    tasks=[]
    for role,g in G.groupby('role'):
        def add(lbl,s,ci=False):
            if len(s)>=5:tasks.append((role+lbl,s.index,ci))
        add('',g,role in ['test','held','ordinary'])
        if role=='cluster':continue
        for tag,l,h in [('21',21,22),('22',22,23),('22a',22,22.5),('22b',22.5,23),('23',23,23.5)]:
            t=g[g.r.ge(l)&g.r.lt(h)]
            add(tag,t,tag in ('21','22'))
            if tag in ('21','22') and role in ['HLC','GPS1+']:add(tag+'both',t[t.refmag.ge(l)&t.refmag.lt(h)])
        if role in ['QSO','held']:
            for name,t,n in ([('21',g[g.r.ge(21)&g.r.lt(22)],10),('22',g[g.r.ge(22)&g.r.lt(23)],5)] if role=='QSO' else [('',g,10)]):
                if len(t):out['apertures'][role+name]=chk.apertures(t,n)
        for b,t in ([('',g)] if role in ['test','held'] else [('21',g[g.r.ge(21)&g.r.lt(22)]),('22',g[g.r.ge(22)&g.r.lt(23)])]):
            add(b+'/dual',t[np.isfinite(st.X[t.index,0,7:9]).all(1)])
            for label,q in [('single',t.runs==1),('multi',t.runs>1),('short',t.span<10),('long',t.span>=10),('edge',t.edge<.05),('core',t.edge>=.05),('two',(t.T10app>0)&(t.T01app>0)),('full',t.Tapp==t.visits),('fallback',t.Tapp==0),('strict',t.strict)]:
                add(b+'/'+label,t[q])
            for cam,u in t.groupby('cam'):add(b+'/'+str(cam),u)
    with old.ProcessPoolExecutor(max_workers=min(12,int(os.environ['SLURM_CPUS_PER_TASK'])//2),mp_context=old.get_context('fork')) as ex:
        out['pm']=dict(ex.map(part,tasks))
    if stage=='eval':
        out['cluster']=st.cluster(G[G.role.eq('cluster')])
        out['strata']=chk.cluster()
    if stage=='dev':out['gate']=gate(out['pm'])
    save_json(D/('stats_'+stage+'.json'),clean(out))

if __name__=='__main__':
    for stage in sys.argv[1:]:
        if stage.startswith('+'):
            from .stellar_work_v221 import run
            run(stage[1:])
        science(stage.lstrip('+'))
