"""One solve per connected network. Counterfactuals use its frozen final precision."""
from . import stellar_frames_v213 as kernels
from .stellar_frames_v213 import (pd,np,os,digest,read_summary,save_json,clean,xy,jac,local,
  component,eligible,solve,sums,connected_components,sp,phot_noise,GPATH,W,Path,ProcessPoolExecutor,get_context)
from .stellar_replay_v214 import V,B,prod
from .stellar_terms_v214 import add_cross
import sys
SW=['C0','localJ','apoK','apoL','galK','noNSC','noGamma']
def direct_j(f):
    v=xy(f)-xy(f,'j')
    for k,i in f.groupby('component').indices.items():
        n=f.gi0.to_numpy()[i].astype(int)
        v[i]-=prod.CTX[1][k][2][n]-prod.CTX[-1][k][2][n]
    return v
def relative(f,gamma,noise):
    y=np.zeros((len(f),2))
    for k,r in gamma.items():
        if not r['enabled']:continue
        i=np.where((f.kind==k)&(f.prole=='galaxy')&f.geom.fillna(False))[0] if 'geom' in f else np.where((f.kind==k)&(f.prole=='galaxy')&f.z.between(.001,4.89))[0]
        if not len(i):continue
        a=f.iloc[i]
        x=(jac(a)@a[['ze','zn']].to_numpy()[:,:,None])[:,:,0]
        y[i]=r['learn']['gamma']*x
        if noise is not None:noise[i]+=x[:,None,:]*phot_noise([214],'gamma'+k)[:,:,None]*r['learn']['se']
    return y
class Effects:
    def __init__(self,gamma,diagnose):
        self.gamma=gamma
        self.diagnose=diagnose
    def __call__(self,f,corr,noise):
        g=relative(f,self.gamma,noise)
        if self.diagnose:
            apo=f.kind.eq('APO/r').to_numpy()
            star=f['sample'].eq('anchor').to_numpy()
            total=corr.sum(1)+g
            self.y=np.stack([total,total-direct_j(f),corr[:,0]*(apo&star)[:,None],
                  corr[:,1]*(apo&star)[:,None],corr[:,0]*(apo&~star)[:,None],
                  corr.sum(1)*(~apo)[:,None],g],axis=-1)
        corr[:,0]+=g
    def finish(self,f,idx,w0,weight,blocks,apply,r):
        w=w0*weight[:,None,None]
        power=np.trace(w,axis1=1,axis2=2)
        ga=f['sample'].eq('anchor').to_numpy()
        self.share=np.bincount(idx,weights=power*ga)/np.bincount(idx,weights=power)
        self.eff=np.bincount(idx,weights=power)**2/np.bincount(idx,weights=power**2)
        self.res={str(k):np.percentile(local(f.iloc[v],r[v]),[16,50,84],axis=0)
                  for k,v in f.groupby('sample').indices.items()}
        if not self.diagnose:return
        rhs=sums(idx,w@self.y).reshape(-1,len(SW))
        for ii,sid,U,inv,t,H,T,h in blocks:
            rhs-=T@sums(sid,h.transpose(0,2,1)@self.y[ii]).reshape(-1,len(SW))
        self.response=apply(rhs).reshape(-1,2,len(SW))
def connected(f,names):
    i=names.get_indexer(f.group)
    assert min(i)>=0
    sid=pd.factorize(f.sid)[0]
    first=np.zeros(sid.max()+1,int)
    first[sid]=i
    edges=sp.coo_matrix((np.ones(len(f)),(i,first[sid])),shape=(len(names),len(names)))
    return pd.Series(connected_components(edges,directed=False)[1],index=names)
def prepare(f,union):
    anchor=f[f['sample']=='anchor']
    ref=f[f['sample']=='ref']
    a,g,v=eligible(ref,anchor)
    if union:
        # Iteratively remove unsupported singleton galaxy links before solving the union.
        v=ref[ref.group.isin(g)]
        v=v[v.groupby('sid').group.transform('nunique')>=2]
        names=pd.Index(sorted(g|a))
    else:names=pd.Index(sorted(v.group.unique()))
    anchors=anchor[anchor.group.isin(names)]
    t=pd.concat([v,anchors],ignore_index=True)
    t['gconn']=t.group.map(connected(v,names))
    t['link']=t.group.map(connected(t,names))
    if union:t=t[t.link.isin(t.link[t['sample']=='anchor'])]
    assert t.groupby('link').component.nunique().max()==1
    return t
def graph(task):
    label,modes=task
    file=V/('private_piece_%s_%d.parquet'%(modes,label))
    note=file.with_suffix('.json')
    if note.exists():
        saved=read_summary(note)
        assert saved['sign']==SIGN and digest(file)==saved['sha']
        return pd.read_parquet(file),saved['stats']
    f=DATA.iloc[IX[label]].reset_index(drop=True)
    names=pd.Index(sorted(f.group.unique()))
    tab=pd.DataFrame(index=names)
    tab['conn']=f.groupby('group').gconn.first()
    tab['link']=label
    tab['component']=f.component.iat[0]
    summary={}
    for m in modes:
        d=f if m in 'HU' else f[f['sample'].eq('ref' if m=='G' else 'anchor')]
        op=Effects(GAMMA,HIST or not m=="U")
        y,v,meta=solve(d,names,names.get_indexer(d.group),'H' if m=='U' else m,TERMS,
                      draws=not HIST,extra=op,prior=True)
        tab[[m+'x',m+'y']]=y
        if HIST:
            for j,s in enumerate(SW):tab[[m+s+'x',m+s+'y']]=op.response[:,:,j]
        else:
            tab[m+'draw']=list(v.reshape(len(v),-1))
            if m!='U':
                for sub in ['noGamma','localJ']:
                    tab[[m+sub+'x',m+sub+'y']]=op.response[:,:,SW.index(sub)]
        tab[m+'count']=d.groupby('group').sid.nunique()
        tab[m+'power']=op.share
        tab[m+'eff']=op.eff
        summary[m]=dict(**meta,residual=op.res,share=np.percentile(op.share,[10,50,90]),effective=np.percentile(op.eff,[10,50,90]))
    tab.to_parquet(file,compression='zstd')
    save_json(note,clean(dict(sign=SIGN,sha=digest(file),stats=summary)))
    print('graph',modes,label,len(f),len(tab),flush=True)
    return tab,summary
def run():
    global DATA,TERMS,GAMMA,MODES,HIST,SIGN,IX
    assert os.environ['SLURM_JOB_ID']
    HIST='old' in sys.argv
    kernels.ND=48
    prod.setup(B)
    src=GPATH if HIST else V/'private_join.parquet'
    lock=W/'model.json' if HIST else V/'terms.json'
    cfg=read_summary(lock)
    assert HIST or digest(Path('docs/protocol_v214.md'))==cfg['protocol']
    TERMS=read_summary(W/'model.json')['terms'] if HIST else cfg['terms']
    GAMMA={} if HIST else cfg['gamma']
    columns=('sample sid kind group component prole gi0 sigma_east_mas sigma_north_mas '
        'a0 a1 a2 a3 cx cy jx jy dxe dxn mag z ze zn obs_gi').split()+kernels.GP
    columns+=[p+b for p in ['B','v'] for b in ['u','g','r','i','z','Y','VR']]
    f=pd.read_parquet(src,columns=columns,filters=[('sample','in',['ref','anchor'])])
    if not HIST:add_cross(f)
    for union in ([False] if HIST else [False,True]):
        MODES='U' if union else 'GAH'
        name='old' if HIST else MODES
        end=V/(name+'.json')
        file=V/('private_'+name+'.parquet')
        sign=[digest(src),digest(lock),digest(Path(__file__)),digest(Path(kernels.__file__))]
        if end.exists():
            prior=read_summary(end)
            assert prior['sign']==sign and digest(file)==prior['sha']
            continue
        DATA=prepare(f,union)
        labels=DATA.groupby('link').size().sort_values(ascending=False)
        print(name,len(labels),len(DATA),labels.iloc[0],flush=True)
        IX=DATA.groupby('link').indices
        SIGN=sign
        tasks=[(l,m) for l in labels.index for m in MODES]
        with ProcessPoolExecutor(8,mp_context=get_context('fork')) as pool:
            parts=list(pool.map(graph,tasks))
        stats=[];pieces=[]
        for i in range(0,len(parts),len(MODES)):
            current=parts[i:i+len(MODES)]
            joined=current[0][0]
            for frame,_ in current[1:]:
                assert joined.index.equals(frame.index)
                joined=joined.join(frame.drop(columns=['conn','component','link']))
            pieces.append(joined)
            stats.append({k:v for _,meta in current for k,v in meta.items()})
        out=pd.concat(pieces)
        assert out.index.is_unique
        out.to_parquet(file,compression='zstd')
        save_json(end,clean(dict(sign=sign,sha=digest(file),groups=len(out),components=len(labels),stats=stats,
           g_modes=out.conn.nunique(),mode=MODES,draws=0 if HIST else kernels.ND)))
    if not HIST:
        from .stellar_support_v214 import run as support
        support()
if __name__=='__main__':run()
