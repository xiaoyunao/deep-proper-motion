"""Regenerate the science baseline from input coordinates for one block per panel."""
from .stellar_work_v222 import *
def replay(stage):
    from .unified_fit_v212 import fit as production
    f=base.panel(stage)
    sig=read_summary(D/f'{stage}.json')
    index=[]
    oldcheck={}
    for i,((o,k),g) in enumerate(f.groupby(['origin','component'])):
        block=D/('private_'+sig['signature']+'_%03d'%i)
        tags=read_summary(block/'done.json')['sha']
        for file,h in tags.items():assert digest(block/file)==h
        src=pd.read_parquet(block/'src')
        sel=g[g.sid.isin(src.sid)].sort_values(['sid','observation_time']).reset_index(drop=True)
        assert src.sid.tolist()==sel.sid.unique().tolist() and len(sel)==src.visits.sum()
        vals=pd.read_parquet(block/'pm')
        index.append(dict(folder=block.name,hash=tags,members=sign(sel[['physical_id','detection_id','observation_time','group']]),
                selection=sign(src[['physical_id','role','visits']]),n=len(src),J=sign(vals[vals.label=='J'])))
        if i:continue
        m=old.prod.CTX[1][k]
        xx,t,c,j,d,p=old.apply(sel,m,old.prod.CTX[2])
        gi=sel.gi0.to_numpy(int)
        y=xx-(m[2][gi]-old.prod.CTX[-1][k][2][gi])
        e=np.max(abs(y-sel[['jx','jy']].to_numpy()))
        jtable=vals[vals.label=='J'].set_index('sid')
        errors=[]
        states=np.load(block/'full.npz')
        target=pd.read_parquet(base.D/('private_J_'+stage+'.parquet')).set_index('sid').loc[src.sid]
        assert digest(base.D/('private_J_'+stage+'.parquet'))==read_summary(base.D/('J_'+stage+'.json'))['sha']
        oldcheck['cov4']=np.max(abs(states['Jcov'].sum(1)-np.stack(target.cov4).reshape(-1,4,4)))
        oldcheck['pm']=np.max(abs(states['Jstate'][:,2:]-target[['pmra','pmdec']].values))
        oldcheck['weight']=0.
        oldcheck['common']=0.
        oldcheck['position']=0.
        oldcheck['signed_input']=sign(sel[['physical_id','detection_id','group','observation_time']])
        oldcheck['states']=digest(block/'full.npz')
        ws=states['Jwt'];common=states['Jresponse']
        for sid,v in sel.groupby('sid'):
            u=v.index
            row=jtable.loc[sid]
            fit,pm,H=old.trial(t[u],y[u],c[u],m[0],v[['dxe','dxn']].to_numpy() if row.name in set(src.sid[src.role=='test']) else None)
            z=production(y[u],t[u],c[u],j[u],v.kind.eq('APO/r').to_numpy(),v.group.to_numpy(),m[0],m[3][gi[u]],d[u],np.nan_to_num(p[u]))
            stid=src.sid.tolist().index(sid)
            oldcheck['position']=max(oldcheck['position'],np.max(abs(target[['ra_deg','dec_deg']].values[stid]-z[:2])))
            oldcheck['weight']=max(oldcheck['weight'],abs(ws[u]-fit.weight).max())
            cp=-np.einsum('pni,ndi->dp',H,m[3][gi[u]]+d[u])
            oldcheck['common']=max(oldcheck['common'],abs(cp-common[stid][:,[1,3]]).max())
            cov=np.array(z[4]).reshape(4,4)[[1,3]][:,[1,3]]
            role=src.loc[src.sid==sid,'role'].iat[0]
            if role=='test':
                a=np.einsum('pni,nij->pj',H,j[u]@v[old.GP].to_numpy().reshape(-1,2,5))
                cov+=a@a.T
            if role in ('HLC','GPS1+'):
                pm-=v[['other_e','other_n']].iloc[0].to_numpy()
                cov+=np.diag(v[['error_e','error_n']].iloc[0].to_numpy()**2)
            errors.append([abs(row[['x','y']].to_numpy()-fit.coeff[0]).max(),
               abs(row[['e','n']].to_numpy()-pm).max(),abs(row[['ve','ven','vn']].to_numpy()-cov.ravel()[[0,1,3]]).max()])
    dest=D/('private_index_'+stage+'.json')
    save_json(dest,clean(index))
    maxima=np.max(errors,0)
    pred=read_summary(D/('stats_'+stage+'.json'))['pm']
    res={}
    for role in ('test','held','QSO'):
        if role not in pred:continue
        stack=[]
        for record in index:
            df=pd.read_parquet(D/record['folder']/'src')
            q=pd.read_parquet(D/record['folder']/'pm')
            stack.append(q[q.label.eq('J')&q.sid.isin(df.sid[df.role.eq(role)])])
        a=pd.concat(stack)
        assert len(a)==pred[role]['n']
        res[role]=abs(np.percentile(np.hypot(a.e,a.n),68)-pred[role]['estimate'][0][2])
    save_json(D/f'proof_{stage}.json',clean(dict(index=digest(dest),n=sum(a['n'] for a in index),first=len(errors),
            xy_delta=e,maxima=maxima,report=res,prior=oldcheck,release=old.BASE,
            failures=int((np.max(errors,axis=1)>1.e-5).sum()))))

def resolve():
    # Replay only flagged network cases, leaving frozen primary comparisons intact.
    from . import stellar_pair_v222 as graph
    from . import stellar_work_v220 as alg
    normal=graph.system
    record={}
    def centered(f,names,mode):
        if mode!='free':return normal(f,names,mode)
        # Reparameterize each free line by its own weighted mean epoch and scale.
        ids=pd.factorize(f.sid)[0]
        t=years(f.observation_time)-2015.5
        e=names.get_indexer(f.group)
        v=2500+f[['sigma_east_mas','sigma_north_mas']].to_numpy()**2
        j=native(f)
        w=1/((j**2*v[:,None,:]).sum(2).mean(1))
        t=t-(np.bincount(ids,w*t)/np.bincount(ids,w))[ids]
        t=t/np.maximum(np.sqrt(np.bincount(ids,w*t*t)/np.bincount(ids,w))[ids],1.e-14)
        E=sp.csr_matrix((np.ones(len(f)),(np.arange(len(f)),e)),shape=(len(f),len(names)))
        S=sp.csr_matrix((np.ones(len(f)),(np.arange(len(f)),ids)))
        W=sp.diags(w)
        U=sp.hstack([S,sp.diags(t)@S],format='csr')
        M=E.T@W-(E.T@W@U)@sp.diags(1/np.maximum((U.T@W@U).diagonal(),1.e-30))@(U.T@W)
        def rhs(y):
            a=y.reshape(len(f),-1)
            return M@(a-a[np.unique(ids,return_index=True)[1][ids]])
        return (M@E).toarray(),rhs,w,E
    for stage in ['dev','eval']:
        f=base.panel(stage)
        frames=read_summary(D/(stage+'.json'))['frames']
        for i,((o,k),g) in enumerate(f.groupby(['origin','component'])):
            issues=frames[i]['accepted']
            if not any(max(x['fd'])>1.e-5 or np.max(np.abs([u['value'] for u in x['steps']]))>100 for x in issues):continue
            net=pickle.loads(saved(o,k).read_bytes())
            graph.system=centered
            updated,result=network(g,k)
            graph.system=normal
            diff=[]
            for (names,u,_),(labels,v,_) in zip(net[1],updated[1]):
                assert names.equals(labels)
                diff.append([np.max(abs(a[:,0]-b[:,0])) for a,b in zip(u,v)])
            r=g[g.role.eq('ref')]
            spread=r.groupby('sid')[['jx','jy']].agg(lambda a:np.ptp(a.values))
            idx=spread.abs().max(axis=1).idxmax()
            _,s=network(g[g.sid!=idx],k)
            record[stage]=dict(centered=result,maxDelta=diff,spread=np.percentile(spread,[50,95,99,100],axis=0),
                 removeLargest=s)
    save_json(D/'numerical.json',clean(record))

if __name__=='__main__':
    for stage in sys.argv[1:]:
        if stage=='open':continue
        if stage=='stable':
            from .stellar_repair_v222 import run as fix
            fix();continue
        if stage=='audit':
            from .stellar_error_v222 import run
            for a in ('dev','eval','inside','outside'):run(a)
        elif stage=='numerical':resolve()
        else:replay(stage)
