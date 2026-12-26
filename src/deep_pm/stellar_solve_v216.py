"""One common instrument response. Rebuild only local zero points on signed visits."""
from .stellar_network_v215 import (kernels as ker,Original,peel,connected,basis,prod,ProcessPoolExecutor,
    get_context,clean,pd,np,os,read_summary,save_json,digest,Path,B,V,O,BASE)
from .stellar_design_v216 import D,OUT
from .stellar_graph_v214 import direct_j
from .unified_fit_v212 import apply
import sys

# Earlier projection did not include observation_time required by apply for Gaia.
# Reuse only independent galaxy-only checkpoints made with identical input columns.
PURE='b4517309508682314ecc53b4c45a75474d9d26b1e54ba5ba6addc363d11a062b'

def setup_targets(g):
    g['prole']=np.where(g.pointlike,'point','galaxy')
    g['dc']=(g.obs_gi-.7).fillna(0.)
    g['dm']=(g.r-21).fillna(0.)
    g['geom']=g.sec_z.between(1.,5.)&np.isfinite(g.ze)&np.isfinite(g.zn)

class Frozen(Original):
    def __call__(self,f,corr,noise):
        super().__call__(f,corr,noise)
        ga=f['sample'].eq('anchor').to_numpy()
        if not ga.any():return
        g=f[ga].copy()
        setup_targets(g)
        m=prod.CTX[1][g.component.iloc[0]]
        y,t,c,j,d,photo=apply(g,m,prod.CTX[2])
        corr[ga,0]=direct_j(g)
        np.testing.assert_allclose(ker.xy(g)-y,corr[ga,0],atol=1e-5,rtol=0)
        for i,key in enumerate(('sdss_gi','sdss_mag')):
            d+=photo[:,None,:,i]*ker.phot_noise(g.sid.to_numpy(),key)[:,:,None]
        noise[ga]=d
    def finish(self,f,idx,w0,weight,blocks,apply,r):
        self.neff=np.bincount(idx,weight)**2/np.bincount(idx,weight**2)

def part(task):
    label,mode=task
    file=TMP/f'{label}-{mode}.parquet'
    note=file.with_suffix('.json')
    if note.exists():
        q=read_summary(note)
        allowed=[SIGN]
        if mode in 'LG':allowed.append(SIGN[:3]+[PURE]+SIGN[4:])
        assert q['sign'] in allowed and digest(file)==q['sha']
        return q['out']
    f=F.iloc[IX[label]]
    f=f[f['sample'].eq('anchor' if mode=='A' else 'ref')] if mode!='H' else f
    names=pd.Index(sorted(f.group.unique()))
    k=f.component.iat[0]
    ix=prod.CTX[1][k][1].get_indexer(names)
    assert ix.min()>=0 and f.component.nunique()==1
    f=f.reset_index(drop=True)
    js=prod.CTX[1][k][2][ix]-prod.CTX[-1][k][2][ix]
    kernel=None
    if len(f)>350000 and len(names)>900:
        from .stellar_cg_v214 import compile_local
        kernel=compile_local()
    fx=Frozen()
    print('start',label,mode,len(f),len(names),flush=True)
    y,v,out=ker.solve(f,names,names.get_indexer(f.group),mode if mode!='L' else 'G',{},
                      draws=True,extra=fx,fixed_updates=6,prior=True,matrix_free=kernel)
    if mode in 'GL':
        late=names.str.startswith('NSC:')
        if not late.any():late=np.ones(len(names),bool)
        y-=np.median(y[late]-js[late],axis=0)
        v-=np.median(v[late],axis=0)
    assert np.isfinite(v).all()
    x=pd.DataFrame(y,index=names,columns=[mode+'x',mode+'y'])
    x[mode+'last']=fx.last_update
    x[mode+'neff']=fx.neff
    x[mode+'draw']=list(v.reshape(len(names),-1))
    if mode in 'GL':x['conn' if mode=='L' else 'common']=label
    out['abs_deviation']=np.percentile(abs(y-js),[50,95],axis=0)
    out['neff']=np.percentile(fx.neff,[5,50,95])
    x.to_parquet(file)
    save_json(note,clean(dict(sign=SIGN,sha=digest(file),out=out)))
    return out

def graph(stage):
    global F,IX,SIGN,TMP
    dev=stage=='dev'
    src=(O/'expanded' if dev else OUT)/'private_join.parquet'
    origin=O if dev else D
    sha=digest(src)
    assert sha==read_summary(origin/'intake.json')['sha']
    path=D/('private_'+stage+'_net.parquet')
    if path.exists() and (D/(stage+'_net.json')).exists():
        assert read_summary(D/(stage+'_net.json'))['sha']==digest(path)
        return
    from .stellar_frames_v213 import GP
    fields=('sample sid physical_id kind group component prole gi0 sigma_east_mas sigma_north_mas '
         'a0 a1 a2 a3 cx cy dxe dxn jx jy ra_deg dec_deg p22 magnitude_error_median magok '
         'pointlike r obs_gi sec_z ze zn chrom origin observation_time').split()+GP
    f=pd.read_parquet(src,columns=fields,filters=[('sample','in',['anchor','ref'])])
    a=f[f['sample']=='anchor']
    f=peel(f[f['sample']=='ref']).reset_index(drop=True)
    assert not set(a.physical_id)&set(f.physical_id)
    f['prole']='galaxy'
    names=pd.Index(sorted(f.group.unique()))
    f['conn']=f.group.map(connected(f,names))
    checks=basis(f)
    tables=[]
    result={}
    if dev:
        assert digest(O/'private_network.parquet')==read_summary(O/'network.json')['sha']
        old=pd.read_parquet(O/'private_network.parquet')[['Lx','Ly','Llast','Ldraw','conn']]
        assert not len(names.difference(old.index))
        assert (f.group.map(old.conn)==f.conn).all()
        tables.append(old)
    os.environ['DPM_CG_THREADS']='7'
    for modes in (['GAH'] if dev else ['L','GAH']):
        if modes=='L':F=f
        else:
            _,_,g=ker.eligible(f,a)
            nam=pd.Index(sorted(g.group.unique()))
            links=connected(g,nam)
            F=pd.concat([g,a[a.group.isin(nam)]],ignore_index=True)
            F['conn']=F.group.map(links)
        IX=F.groupby('conn').indices
        labels=sorted(IX,key=lambda x:-len(IX[x]))
        print('network',stage,modes,len(F),len(labels),[len(IX[i]) for i in labels[:5]],flush=True)
        SIGN=[sha,BASE,modes,digest(Path(__file__)),digest(Path(ker.__file__))]
        TMP=D/('parts-'+stage+'-'+modes+'-'+SIGN[3][:8])
        TMP.mkdir(exist_ok=True)
        if TMP.name.endswith(PURE[:8]):raise RuntimeError("old snapshot")
        for ll in labels:
            for mm in set(modes)&set('LG'):
                p=TMP/(str(ll)+'-'+mm+'.parquet')
                old=TMP.with_name(TMP.name[:-8]+PURE[:8])/p.name
                if not p.exists() and old.with_suffix('.json').is_file():
                    for q in (p,p.with_suffix('.json')):q.symlink_to(old.with_suffix(q.suffix))
        tasks=[(i,m) for i in labels for m in modes]
        with ProcessPoolExecutor(12,mp_context=get_context('fork')) as pool:
            z=list(pool.map(part,tasks))
        for m in modes:
            if not tasks:continue
            table=pd.concat([pd.read_parquet(TMP/f'{i}-{m}.parquet') for i in labels])
            assert table.index.is_unique
            tables.append(table)
            rows=[r for (_,mm),r in zip(tasks,z) if mm==m]
            result[m]=dict(components=len(labels),groups=len(table),visits=sum(r['visits'] for r in rows),
                last=np.percentile(table[m+'last'],[50,95,100]),weak=int((table[m+'last']>.1).sum()),
                neff=np.percentile(table[m+'neff'],[5,50,95]),support=table.index.str.startswith('NSC:').sum())
    net=pd.concat(tables,axis=1)
    assert net.index.is_unique
    net.to_parquet(path)
    save_json(D/(stage+'_net.json'),clean(dict(sha=digest(path),source=sha,checks=checks,code=SIGN,summary=result)))
    print('complete',stage,result,flush=True)

def run(stage):
    assert os.getenv('SLURM_JOB_ID') and digest(B/'v2.12/release.json')==BASE
    ker.ND=48
    prod.setup(B)
    graph(stage)
if __name__=='__main__':run(sys.argv[1])
