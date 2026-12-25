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
def compatible(sign):
    prior=['50ad1a6474b7e590842b744cc52a419c6ad585abc2fbad1da1302c97702505ec',
           '16925a9d67aa3fa83a18bd6eeb9fcd072e563d4ffc233f2e079b390948ee1e37']
    accelerated=['3546f657b5d91f181aae4a1da821c6595db5c852c35395968e184c4139e8c449',
                 '5b29a7164a4e54e96597e04dd1a830ad5fc3b342845cde44c7d75d08a75d10fb',
                 '442bbf2edf5e6c2a2a40f0ef430b41f522257beeb4e565d8457a8325b6133683']
    before_padding=['936d1264409a52a36428dbd7be7a0d2b43b794321aa5a92fed49322186d2e841']+accelerated[1:]
    padded=['cac850995f911a65d772e82dfffdfdfe8f7c1bdb93780aa82b0cc1c31b2cd071',
            '8275695c3b7313b8a8a5771fa278e03ce74cb62d4802f4ec0693dfe30b6259f2',accelerated[2]]
    return sign==SIGN or sign[:2]==SIGN[:2] and sign[2:] in (prior,accelerated,before_padding,padded)

def graph(task):
    label,modes=task
    file=V/('private_piece_%s_%d.parquet'%(modes,label))
    fast=file.with_name('fast_'+file.name)
    if 'union' in sys.argv or 'union2' in sys.argv or 'large' in sys.argv or (fast.with_suffix('.json').exists() and not file.with_suffix('.json').exists()):file=fast
    note=file.with_suffix('.json')
    if note.exists():
        saved=read_summary(note)
        assert compatible(saved['sign']) and digest(file)==saved['sha']
        if saved['stats'][modes]['final_step_mas']<=.1:
            return pd.read_parquet(file),saved['stats']
        file=file.with_name('converged_'+file.name)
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
        use_cg=len(d)>400000 and not HIST
        if use_cg:
            from .stellar_cg_v214 import compile_local
            kernel=compile_local()
        y,v,meta=solve(d,names,names.get_indexer(d.group),'H' if m=='U' else m,TERMS,
                      draws=not HIST,extra=op,prior=True,matrix_free=kernel if use_cg else None,
                      resume=(file.with_suffix('.npz'),SIGN) if use_cg else None)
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
def run_in_new_process():
    # Avoid forking a Python worker after a threaded OpenMP comparison.
    os.execv(sys.executable,[sys.executable,'-um','deep_pm.stellar_graph_v214',*sys.argv[1:]])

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
    isolate='union' in sys.argv or 'union2' in sys.argv
    large='large' in sys.argv
    single='single' in sys.argv
    if isolate and not (V/'agreement.json').exists():
        # Compare the exact direct and matrix-free equations on a real, previously resolved piece.
        from .stellar_cg_v214 import compile_local
        DATA=prepare(f,False)
        IX=DATA.groupby('link').indices
        label=3
        a=DATA.iloc[IX[label]].reset_index(drop=True)
        names=pd.Index(sorted(a.group.unique()))
        old=V/('private_piece_H_%d.parquet'%label)
        assert digest(old)==read_summary(old.with_suffix('.json'))['sha']
        target=pd.read_parquet(old).loc[names]
        x,r,meta=solve(a,names,names.get_indexer(a.group),'H',TERMS,extra=Effects(GAMMA,True),prior=True,matrix_free=compile_local())
        errors=[abs(x-target[['Hx','Hy']].to_numpy()).max(),abs(r.reshape(len(x),-1)-np.stack(target.Hdraw)).max()]
        print('real agreement',errors,flush=True)
        assert max(errors)<1.e-4
        save_json(V/'agreement.json',clean(dict(groups=len(x),visits=len(a),max_mas=errors)))
        return run_in_new_process()
    for union in ([False] if HIST else [False,True]):
        if (isolate or single) and not union:continue
        if large and union:continue
        MODES='U' if union else 'GAH'
        name='old' if HIST else MODES
        if isolate or large:name='fast_'+name
        end=V/(name+'.json')
        file=V/('private_'+name+'.parquet')
        sign=[digest(src),digest(lock),digest(Path(__file__)),digest(Path(kernels.__file__))]
        sign.append(digest(Path(__file__).with_name('stellar_cg_v214.py')))
        SIGN=sign
        if end.exists():
            prior=read_summary(end)
            assert compatible(prior['sign']) and digest(file)==prior['sha']
            continue
        DATA=prepare(f,union)
        labels=DATA.groupby('link').size().sort_values(ascending=False)
        print(name,len(labels),len(DATA),labels.iloc[0],flush=True)
        IX=DATA.groupby('link').indices
        SIGN=sign
        tasks=[(l,m) for l in labels.index for m in MODES]
        if large:tasks=[(0,'G'),(0,'H')]
        if single:
            last=DATA.groupby('link').group.max()
            absent=DATA[DATA.group==DATA.link.map(last)].groupby('link')['sample'].nunique()
            print('single-class trailing',absent[absent==1].index.to_list(),flush=True)
            tasks=[(l,m) for l,m in tasks if l!=0]
        with ProcessPoolExecutor(8,mp_context=get_context('fork')) as pool:
            parts=list(pool.map(graph,tasks))
        if large or isolate or single:return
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
    if not HIST and not isolate:
        from .stellar_support_v214 import run as support
        support()
if __name__=='__main__':run()
