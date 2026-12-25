"""Fixed identities. Change one of network, reference response, direct i D at a time."""
from .stellar_network_v215 import (O,B,V,BASE,pd,np,os,read_summary,save_json,digest,Path,
    kernels as ker,prod,ProcessPoolExecutor,get_context,clean,add_cross)
from .stellar_intake_v215 import W
from .stellar_final_v214 import matched,profile,local,xy,jac,relative,refit,GP
from .unified_fit_v212 import apply
import hashlib
from copy import deepcopy

def i_model(terms):
    s=deepcopy(terms['DECam/i']['point'])
    assert s['use']==[True,False,False,True,True] and s['colour']=='iz'
    s['use']=[True,False,False,False,False]
    return {'DECam/i':{'point':s}}

def positions(g,k,h):
    g['prole']=np.where(g.pointlike,'point','galaxy')
    g['dc']=(g.obs_gi-.7).fillna(0.)
    g['dm']=(g.r-21).fillna(0.)
    g['geom']=g.sec_z.between(1.,5.)&np.isfinite(g.ze)&np.isfinite(g.zn)
    m=prod.CTX[1][k]
    base,t,c,j,d,photo=apply(g,m,prod.CTX[2])
    for l,tag in enumerate(('sdss_gi','sdss_mag')):
        d+=photo[:,None,:,l]*ker.phot_noise(g.sid.to_numpy(),tag)[:,:,None]
    gi=g.gi0.to_numpy(int)
    v={'J':xy(g,'j')}
    np.testing.assert_allclose(base-(m[2][gi]-prod.CTX[-1][k][2][gi]),v['J'],rtol=0,atol=1e-5)
    e={'J':m[3][gi]+d}
    inc,use,draw=ker.component(g,IM,True)
    full,_,u=ker.component(g,MODEL,True)
    full[:,0]+=relative(g,GAMMA,u)
    flag=g.kind.eq('DECam/i')&g.pointlike
    ii=np.where(flag)[0]
    np.testing.assert_allclose(full[ii,0],inc[ii,0],atol=1e-9)
    g['iuse']=use[:,0]
    g['iobs']=g.kind.eq('DECam/i')
    g['sky_i']=g.iuse&g.newnight
    g['group_i']=g.iuse&g.newgroup
    for tag,b in [('L','L'),('R','G')]:
        offset=h[[b+'x',b+'y']].to_numpy()
        v[tag]=base-offset
        z=np.zeros_like(draw)
        valid=h[b+'draw'].notna().to_numpy()
        if valid.any():z[valid]=np.stack(h[b+'draw'][valid]).reshape(-1,48,2)
        e[tag]=d+z
        if tag=='R':
            v['G']=xy(g)-offset-full.sum(1)
            e['G']=u+z
    for a,b in zip('JLR','IKS'):
        v[b]=v[a]-inc[:,0]
        e[b]=e[a]+draw
    v['X']=v['G']+inc[:,0]
    v['Y']=v['X']+full[:,2]*flag.to_numpy()[:,None]
    e['X']=e['G']-draw
    # No point i coefficients or i-band photometric noise remain for Y.
    e['Y']=e['G'].copy()
    e['Y'][ii]-=u[ii]
    if 'Px' in h:v['P']=base-h[['Px','Py']].to_numpy()
    return t,c,j,v,e

def partition(n):
    note=TMP/(n+'.json')
    if note.exists():
        r=read_summary(note)
        assert r['fit']==FIT and all(digest(TMP/k)==v for k,v in r['parts'].items())
        return
    results=[];pos=[]
    for k,q in F.iloc[SETS[n]].groupby('component'):
        g=q.sort_values(['sid','observation_time']).reset_index(drop=True)
        h=GR.reindex(g.group)
        t,c,j,v,e=positions(g,k,h)
        truth=g[['dxe','dxn']].to_numpy()
        prior=j@g[GP].to_numpy().reshape(-1,2,5)
        take=g.iuse&g['sample'].isin(['test','QSO'])
        if take.any():
            a=g[take]
            p=a[['sid','origin','group','night','sample','strict','r','ze','zn','newnight','newgroup']].copy()
            p['iz']=a.Bi-a.Bz
            for m in 'JILKRSG':
                diff=(v[m]-truth)[take]
                # QSO positions have no propagated Gaia origin. Subtract the
                # fixed sky location in graph coordinates before any rotation.
                qs=a['sample'].eq('QSO').to_numpy()
                if qs.any():
                    fixed=pd.DataFrame(v['J'][take][qs]).groupby(a.sid.to_numpy()[qs]).transform('mean')
                    diff[qs]-=fixed.to_numpy()
                p[[m+'e',m+'n']]=local(a,diff)
            pos.append(p)
        src=g.drop_duplicates('sid')
        idx=np.r_[src.index,len(g)]
        out=src[['sid','sample','origin','mode','zone','r','je','jn','pointlike','strict','thin','stable',
                'other_e','other_n','error_e','error_n','jsee','jsen']].reset_index(drop=True)
        gb=g.groupby('sid',sort=False)
        out['early']=gb.group.first().str.rsplit(':',n=1).str[0].to_numpy()
        out['late']=gb.night.last().to_numpy()
        out['span']=(gb.observation_time.max()-gb.observation_time.min()).to_numpy()/365.25
        out['plotmag']=out.r.where(out['sample']!='held',gb.Br.median().to_numpy())
        sd=g.kind.eq('APO/r')
        out['joint']=(sd.groupby(g.sid).any()&(~sd).groupby(g.sid).any()).to_numpy()
        out['newpair']=(g.newgroup[sd].groupby(g.sid[sd]).all().reindex(src.sid,fill_value=False).to_numpy()&
                        g.newnight[~sd].groupby(g.sid[~sd]).all().reindex(src.sid,fill_value=False).to_numpy())
        for a in ('iuse','sky_i','group_i','iobs'):out[a]=gb[a].sum().to_numpy()
        rec=[]
        for b,(lo,hi) in enumerate(zip(idx,idx[1:])):
            sl=slice(lo,hi)
            if hi-lo<2 or np.ptp(t[sl])==0:continue
            row=dict(row=b)
            a=truth[sl] if out['sample'].iat[b]=='test' else None
            for m in 'JI'+('LKRSGXY' if out.strict.iat[b] else '')+('P' if out.thin.iat[b] else ''):
                copy={'I':'J','K':'L','S':'R','X':'G'}.get(m)
                if copy and not out.iuse.iat[b]:
                    for axis in ['e','n','se','sn','pme','pmn']:row[m+axis]=row[copy+axis]
                    continue
                pm,r,se,_,_=refit(t[sl],v[m][sl],c[sl],prod.CTX[-1][k][0],a,e[m][sl] if m in e else None,prior[sl])
                for i,q in enumerate('en'):
                    row[m+q]=r[i]
                    row[m+'s'+q]=se[i]
                    row[m+'pm'+q]=pm[i]
            rec.append(row)
        if rec:results.append(out.join(pd.DataFrame(rec).set_index('row'),how='inner'))
    parts={}
    for rows,suffix in [(results,'.parquet'),(pos,'.pos')]:
        if rows:
            path=TMP/(n+suffix)
            pd.concat(rows,ignore_index=True).to_parquet(path,index=False)
            parts[path.name]=digest(path)
    save_json(note,dict(fit=FIT,parts=parts))

def unseen(f):
    import pyarrow.parquet as pq
    f['unseen']=True
    f['newnight']=True
    f['newgroup']=True
    for w in [W,V]:
        seen={a:set() for a in ['physical_id','gid','night','group']}
        pool={a:set(f[a].dropna().unique()) for a in seen}
        for batch in pq.ParquetFile(w/'private_join.parquet').iter_batches(columns=list(seen),batch_size=600000):
            for k in seen:
                seen[k].update(pool[k].intersection(batch.column(k).unique().to_pylist()))
        f['unseen']&=~f.physical_id.isin(seen['physical_id'])&~f.gid.fillna('').isin(seen['gid']-{'',None})
        f['newnight']&=~f.night.isin(seen['night'])
        f['newgroup']&=~f.group.isin(seen['group'])
    return f.groupby('sid').unseen.transform('all')

def run():
    global F,GR,MODEL,GAMMA,IM,SETS,TMP,FIT
    assert os.getenv('SLURM_JOB_ID') and digest(B/'v2.12/release.json')==BASE
    ker.ND=48
    prod.setup(B)
    cfg=read_summary(V/'terms.json')
    MODEL=cfg['terms'];GAMMA=cfg['gamma'];IM=i_model(MODEL)
    src=O/'expanded/private_join.parquet'
    net=read_summary(O/'network.json')
    assert net['sign'][:2]==[digest(src),digest(V/'terms.json')]
    assert digest(O/'private_network.parquet')==net['sha']
    GR=pd.read_parquet(O/'private_network.parquet')
    F=pd.read_parquet(src,filters=[('sample','in',['test','held','QSO','HLC','GPS1+'])])
    assert not F.detection_id.duplicated().any()
    F['strict']=matched(F,GR,'conn')
    F['thin']=matched(F,GR,'quarter')&F.strict
    F['stable']=F.group.map(GR[['Llast','Glast']].max(axis=1)).le(.1).groupby(F.sid).transform('all')
    F['unseen']=unseen(F)
    flow={}
    for k,b in F.groupby('sample'):
        a=b[b.unseen]
        flow[k]=dict(pool=profile(b),fresh=profile(a),strict=profile(a[a.strict]),thin=profile(a[a.thin]))
    signature=hashlib.sha256(pd.util.hash_pandas_object(F[['physical_id','group','detection_id','strict','thin','unseen']],index=False).values.tobytes()).hexdigest()
    F=F[F.unseen].copy()
    add_cross(F)
    assert F.groupby('sid').origin.nunique().max()==1
    lock=clean(dict(signature=signature,flow=flow,protocol=digest(Path('docs/protocol_v215.md')),network=net['sha'],model=net['sign'][1]))
    p=O/'lock.json'
    if p.exists():assert read_summary(p)==lock
    else:save_json(p,lock)
    print('locked',digest(p),{k:s['strict']['n'] for k,s in flow.items()},flush=True)
    FIT=digest(p)+digest(Path(__file__))
    TMP=O/('fit-'+FIT[64:76])
    TMP.mkdir(exist_ok=True)
    SETS={}
    sid=F.sid.to_numpy()
    for name,i in F.groupby('origin').indices.items():
        ns=max(1,int(np.ceil(len(i)/24000)))
        for j,x in enumerate(pd.Series(sid[i]).groupby(sid[i]%ns).indices.values()):
            SETS[name+'_'+str(j)]=i[x]
    with ProcessPoolExecutor(52,mp_context=get_context('fork')) as pool:
        for j,_ in enumerate(pool.map(partition,sorted(SETS,key=lambda k:-len(SETS[k])))):
            if j%15==0:print('fit',j,len(SETS),flush=True)
    tables={}
    for suffix,tag in [('.parquet','motion'),('.pos','position')]:
        df=pd.concat([pd.read_parquet(TMP/(n+suffix)) for n in sorted(SETS) if (TMP/(n+suffix)).exists()],ignore_index=True)
        path=O/('private_'+tag+'.parquet')
        df.to_parquet(path,index=False)
        tables[tag]=digest(path)
        if tag=='motion':
            assert df.sid.is_unique
            a=df.dropna(subset=['je','jn'])
            discrepancy=np.hypot(a.Jpme-a.je,a.Jpmn-a.jn)/np.maximum(1,np.hypot(a.je,a.jn))
            assert discrepancy.max()<1e-4,discrepancy.max()
            b=df[df.iuse==0]
            assert (b.Je==b.Ie).all() and (b.Jn==b.In).all()
            print('replayed',len(a),discrepancy.max(),flush=True)
    save_json(O/'factorial.json',clean(dict(fit=FIT,replayed=len(a),max_relative=discrepancy.max(),no_i=len(b),tables=tables)))
if __name__=='__main__':
    import sys,subprocess
    chain='chain' in sys.argv
    if chain:
        subprocess.run([sys.executable,'-um','deep_pm.stellar_network_v215'],check=True)
    run()
    if chain:
        os.execv(sys.executable,[sys.executable,'-um','deep_pm.stellar_readout_v215'])
