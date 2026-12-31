"""P2c verification and predictive checks for field means; no correction to source or fit."""
from fields_pilot import *
from fields_cv import (metrics,raw,coverage,bootstrap,pack,unpack,byblock,fold,evaluate)
from fields_extract import PUB
from concurrent.futures import ThreadPoolExecutor
from deep_pm.catalogue_v227 import _basis,transport
import healpy as hp
from collections import defaultdict
import gc

BOOK=defaultdict(list)
EXTRA={}
NS=[5,10,20,50,100]
RADII=[.1,.2,.5,1.]
START=time.monotonic()
def log(*args):
    print(round(time.monotonic()-START,2),'s',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,*args,flush=True)
def clean(x):
    if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [clean(v) for v in x]
    if isinstance(x,np.ndarray):return clean(x.tolist())
    if isinstance(x,np.generic):return x.item()
    return x
def save(name,rows,**kw):
    df=pd.DataFrame(rows)
    p=PUB/('06_'+name+'.csv')
    df.to_csv(p,index=False,**kw)
    log(name,len(df))
def xyz(ra,dec):
    return _basis(np.asarray(ra,float),np.asarray(dec,float))[:,0]
def direction(p):
    return np.degrees(np.arctan2(p[:,1],p[:,0]))%360,np.degrees(np.arctan2(p[:,2],np.hypot(*p[:,:2].T)))
def rotate(ra,dec,c):
    # vector analogue of catalogue_v227.transport to paired group centres
    a=_basis(ra,dec);b=_basis(*c)
    den=1+(a[:,0]*b[:,0]).sum(1)
    assert (den>1.e-8).all()
    w=np.einsum('nij,nj->ni',a[:,1:],b[:,0])/den[:,None]
    return ((a[:,1:]-w[:,:,None]*(a[:,0]+b[:,0])[:,None,:])@b[:,1:].transpose(0,2,1)).transpose(0,2,1)

def get_visits(a,meta):
    # v228 verified physical detection identities and exact times against signed T.
    def load(item):
        stage,rec=item
        path=ROOT/stage/'private_join.parquet'
        assert sha(path)==rec['visits']
        f=pd.read_parquet(path,columns=['physical_id','detection_id','group','kind','night','r','zone','mode'],
                          filters=[('sample','=','test')],use_threads=False)
        return f.loc[f.physical_id.isin(a.physical_id)&f.r.gt(15)&f.r.lt(21)&f.zone.eq(3)&
                     f['mode'].eq('joint_multi_epoch')].copy()
    with ThreadPoolExecutor(max_workers=4) as pool:
        v=pd.concat(list(pool.map(load,meta['inputs']['cache'].items())),ignore_index=True)
    assert len(v)==a.nfit.sum() and v.detection_id.is_unique
    idx=a.set_index('physical_id')
    assert np.array_equal(idx.nfit,v.groupby('physical_id').size().reindex(idx.index))
    h=v.kind.eq('APO/r')
    assert np.array_equal(h,v.group.str.startswith('SDSS:'))
    v['sdss']=v.group.str.rsplit(':',n=1).str[0]
    d={}
    for k,mask,c in [('early',h,'sdss'),('late',~h,'group'),('night',~h,'night')]:
        t=v.loc[mask,['physical_id',c]].drop_duplicates()
        assert not t[c].isna().any()
        gg=t.groupby('physical_id')[c].agg(frozenset)
        assert len(gg)==len(a)
        d[k]=gg
        n=t.groupby(c).size().values.astype(float)
        d[k+'_n']=dict(groups=len(n),rows=int(n.sum()),effective=n.sum()**2/np.dot(n,n),peak=n.max()/n.sum())
    EXTRA['physical_support']={k:v for k,v in d.items() if k.endswith('_n')}
    return {k:v for k,v in d.items() if not k.endswith('_n')}

def stars(cat):
    p=OLD/'stellar/private_stars.parquet'
    assert sha(p)==json.loads(p.with_suffix('.json').read_bytes())['sha']
    v=pd.read_parquet(p,use_threads=False)
    u=v.loc[v.use!='gaia'].copy()
    assert u.physical_id.is_unique
    path=HERE/'external.parquet'
    sig=path.with_suffix('.json')
    if sig.exists():
        ticket=json.loads(sig.read_bytes())
        assert ticket['release']==PIN and ticket['sha256']==sha(path)
        return pd.read_parquet(path,use_threads=False)
    def read(ix):
        k,z=ix
        p=cat.bound(k)
        sel=pa.array(z.physical_id.tolist())
        df=[]
        import pyarrow.compute as pc
        for t in pq.ParquetFile(p).iter_batches(columns=['physical_id','response','member_sha','cov'],batch_size=8192,use_threads=False):
            q=t.filter(pc.is_in(t.column(t.schema.get_field_index('physical_id')),value_set=sel))
            if q.num_rows:df.append(q.to_pandas(use_threads=False))
        return pd.concat(df,ignore_index=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        readback=pd.concat(list(pool.map(read,u.groupby('partition',observed=True))),ignore_index=True)
    w=u.merge(readback,on=['physical_id','member_sha'],validate='one_to_one')
    assert len(w)==len(u)
    w.to_parquet(path,index=False)
    sig.write_text(json.dumps(dict(sha256=sha(path),release=PIN,n=len(w))))
    return w
def stationary(cat):
    p=HERE/'panel.parquet'
    ticket=json.loads(p.with_suffix('.json').read_bytes())
    assert ticket['release']==PIN and ticket['parts']==partitions(cat) and sha(p)==ticket['sha256']
    a=pd.read_parquet(p,use_threads=False)
    assert a.physical_id.is_unique and len(a)==ticket['n']
    EXTRA['subset_A']=dict(n=ticket['nA'],k=len(ticket['parts']),**ticket['counts'])
    x=HERE.parent/'attr/signed.parquet'
    q=pd.read_parquet(x,columns=['physical_id','matched'],use_threads=False)
    assert len(q)==2325668 and q.physical_id.is_unique and q.matched.notna().all()
    assert np.array_equal(a.spec,a.physical_id.isin(q.physical_id))
    a['matched']=a.physical_id.isin(q.physical_id[q.matched.astype(bool)])
    assert not ((a.reference_used|a.spec|a.old|a.reserve|a.trained|a.competition)&a.strict).any()
    return a

def halves(g,early,late):
    # Separate complete members by connected component in the run/exposure graph.
    parent={i:i for i in g}
    def root(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]];i=parent[i]
        return i
    seen={}
    for i in g:
        for tag,group in enumerate((early[i],late[i])):
            for key in group:
                j=seen.setdefault((tag,key),i)
                parent[root(i)]=root(j)
    sets=defaultdict(list)
    for i in g:sets[root(i)].append(i)
    a=[];b=[]
    for z in sorted(sets.values(),key=len,reverse=True):
        (a if len(a)<=len(b) else b).extend(z)
    if len(b)<5 or len(a)<5:return
    for h in [early,late]:
        assert set().union(*(h[i] for i in a)).isdisjoint(set().union(*(h[i] for i in b)))
    return np.asarray(a),np.asarray(b)

def cross(panel,name,b,L,R):
    # L/R are groups of random or exposure-disjoint halves and the 48 aligned draws.
    n=len(L)
    row=dict(pop=panel,split=name,fields=n)
    if n>=2:
        xl,dl,nn=map(np.stack,zip(*L));xr,dr,mm=map(np.stack,zip(*R))
        V=dl.transpose(0,2,1)@dr/47.
        row.update(left=int(nn.sum()),right=int(mm.sum()),**byblock(b)[0])
        d=xl-xr
        row.update(diff_rms=np.sqrt((d*d).sum(1).mean()),cross_trace=np.sum((xl-xl.mean(0))*(xr-xr.mean(0)))/(n-1))
        if n>=10:
            kk=np.asarray(b)
            _,idx,c=byblock(kk)
            H=np.column_stack([xl,xr,np.einsum('ni,nj->nij',xl,xr).reshape(n,4),V.reshape(n,4)])
            bag=np.random.default_rng(229).multinomial(len(c),np.ones(len(c))/len(c),2000)
            t=bag@np.stack([np.bincount(idx,weights=a) for a in H.T],axis=1)
            cnt=(bag@c)[:,None]
            avg=t/cnt
            boot=(t[:,4:8]-cnt*avg[:,[0,0,1,1]]*avg[:,[2,3,2,3]])/(cnt-1)
        mat=(xl-xl.mean(0)).T@(xr-xr.mean(0))/(n-1)
        for k,(i,j) in enumerate(((0,0),(0,1),(1,0),(1,1))):
            key=['EE','EN','NE','NN'][k]
            row['raw'+key]=mat[i,j];row['ref'+key]=V[:,i,j].mean()
            row['excess'+key]=mat[i,j]-V[:,i,j].mean()
            if n>=10:
                row[key+'_lo'],row[key+'_hi']=np.quantile(boot[:,k],[.025,.975])
                row[key+'_extra_lo'],row[key+'_extra_hi']=np.quantile(boot[:,k]-avg[:,8+k],[.025,.975])
    return row
def basis_values(a,truth):
    if 'cov' in a:
        c=np.stack(a['cov']).astype(float).reshape(-1,4,4)[:,1::2,1::2]
        d=np.stack(a.response).reshape(-1,48,4)[:,:,1::2].astype(float)
    else:
        c=a[['ve','en','en','vn']].to_numpy(float).reshape(-1,2,2)
        d=np.stack(a.rep).reshape(-1,48,2).astype(float)
    if truth=='zero':
        t=np.zeros((len(a),2));ex=np.zeros_like(c)
    elif truth=='DR3':
        t=a[['TgE','TgN']].to_numpy(float);ex=np.stack(a.Tg).astype(float).reshape(-1,2,2)
    else:
        t=a[['truthE','truthN']].to_numpy(float);ex=np.stack(a.external).astype(float).reshape(-1,2,2)
    assert np.isfinite(c).all() and np.isfinite(ex).all() and np.isfinite(d).all()
    d-=d.mean(axis=1,keepdims=True)
    return a[['E','N']].to_numpy(float)-t,c,d,ex

def sorted_fields(tab):
    # Fixed input order, no PM-based outlier clipping or precision cuts.
    f=tab[['origin','component']].copy()
    assert not f.isna().any().any()
    f['key']=tab.physical_id.map(sha_order)
    return tab.iloc[f.reset_index(drop=True).sort_values(['origin','component','key']).index].reset_index(drop=True)

def run_panel(panel,tab,truth,support=None):
    started=time.monotonic()
    assert len(tab)>0 and tab.physical_id.is_unique
    a=sorted_fields(tab)
    g=a.groupby(['origin','component'],sort=False,observed=True).ngroup().to_numpy()
    sep=np.r_[0,np.flatnonzero(np.diff(g))+1]
    assert len(np.unique(g))==len(sep)
    sizes=np.diff(np.r_[sep,len(a)])
    g=np.repeat(np.arange(len(sep)),sizes)
    ix=np.arange(len(a))
    rank=ix-sep[g]
    run=a.runs.to_numpy(int);r=a.r.to_numpy(float)
    jxyz=xyz(a.ra_deg,a.dec_deg)
    block=hp.ang2pix(8,*direction(np.add.reduceat(jxyz,sep,axis=0)),lonlat=True)
    field_group=block[g]
    tx=xyz(a.ra,a.dec)
    mean_t=np.add.reduceat(tx,sep,axis=0)
    mean_t/=np.linalg.norm(mean_t,axis=1)[:,None]
    c=direction(mean_t)
    rads=2*np.rad2deg(np.arcsin(.5*np.linalg.norm(tx-mean_t[g],axis=1)))
    x,V,d,ex=basis_values(a,truth)
    z=rotate(a.ra.values,a.dec.values,(c[0][g],c[1][g]))
    raw_bins={'all':ix,'one':ix[run==1],'many':ix[run>1]}
    if truth=='DR3':bins=[(15,18),(18,21)]
    else:bins=[(0,21),(21,22),(22,23),(23,23.5)]
    for lo,hi in bins:raw_bins[str(lo)+'_'+str(hi)]=ix[(r>=lo)&(r<hi)]
    for name,y in raw_bins.items():
        if len(y)<10:continue
        BOOK['single'].append(dict(pop=panel,sample=name,**metrics(x[y],V[y]+ex[y]),
                                  **byblock(field_group[y])[0]))
    x=np.einsum('nij,nj->ni',z,x)
    d=d@z.transpose(0,2,1)
    ex=z@ex@z.transpose(0,2,1)
    ind=z@V@z.transpose(0,2,1)-d.transpose(0,2,1)@d/47.
    assert np.isfinite(x).all()
    del V
    basic=(sizes[g]>=10)
    def reduce(which):
        h=g[which]
        starts=np.r_[0,np.flatnonzero(np.diff(h))+1]
        ns=np.diff(np.r_[starts,len(h)])
        gg=h[starts]
        def sum0(f):return np.add.reduceat(f[which],starts,axis=0)
        m=sum0(x)/ns[:,None]
        vv=sum0(d)/ns[:,None,None]
        I=sum0(ind)/ns[:,None,None]**2
        X=sum0(ex)/ns[:,None,None]**2
        R=vv.transpose(0,2,1)@vv/47.
        tot=I+R+X
        return dict(n=ns,E=m[:,0],N=m[:,1],block=block[gg],field=gg,
                    singleFrac=sum0((run==1).astype(int))/ns,
                    radius=np.maximum.reduceat(rads[which],starts),
                    **pack(I,'I'),**pack(X,'X'),**pack(R,'R'),**pack(tot,'V'))
    def row(label,chosen,mincount=10):
        k=np.bincount(g[chosen],minlength=len(sep))
        which=chosen[k[g[chosen]]>=mincount]
        rec=dict(pop=panel,sample=label,fields=int((k>=mincount).sum()),sources=len(which),
                 parentFields=int((sizes>=10).sum()),parentSources=len(a),attempted=int(len(chosen)))
        if len(which):rec.update(median_r=float(np.nanmedian(r[which])),median_nights=float(np.median(a.nights.to_numpy()[which])))
        if rec['fields']>=5:
            m=pd.DataFrame(reduce(which))
            u=m[['E','N']].to_numpy()
            rec.update(**byblock(m.block)[0],**metrics(u,unpack(m,'V')),
                       medianN=np.median(m.n),median_radius=np.median(m.radius))
            for comp in ['I','X','R']:
                for axis in 'EN':
                    rec[comp+'SE'+axis]=np.sqrt(np.median(m[comp+axis*2]))
            # Primary readout and paired block means, treating nested N as repeated looks.
            if label in ('full','21_22','22_23','15_18','18_21'):
                _,_,draws=bootstrap(m.block.values,u)
                for j,axis in enumerate('EN'):
                    rec[axis+'_lo'],rec[axis+'_hi']=np.quantile(draws[:,j],[.00625,.99375])
            if label=='full':
                BOOK['curves'].append(rec)
                return m
        BOOK['curves'].append(rec)
    full=row('full',ix)
    pop_g=sizes>=10
    for name,sel in raw_bins.items():
        if name!='all':row(name,sel)
    for name,m in [('avail',basic),('fixed100',sizes[g]>=100)]:
        row(name+'_full',ix[m])
        for n in NS:row(name+'_'+str(n),ix[m&(rank<n)],n)
    inside=rads<=.1
    enough=np.bincount(g[inside],minlength=len(sep))>=10
    for radius in RADII:
        cuts=basic&(rads<=radius)
        row('aperture_'+str(radius),ix[cuts]);row('paired_'+str(radius),ix[cuts&enough[g]])
    if full is None:
        log(panel,'low support',len(tab),int(pop_g.sum()))
        return
    assert np.array_equal(full.field,np.flatnonzero(pop_g))
    boundary=[np.arange(s,s+n) for s,n in zip(sep[pop_g],sizes[pop_g])]
    serial=np.arange(len(full))
    full['field']=serial
    full['network']=[frozenset([k]) for k in a.component.to_numpy()[sep[pop_g]]]
    first=a.run.astype(str).values
    full['first']=[frozenset(first[idx]) for idx in boundary]
    cuts={'random':[(idx[::2],idx[1::2]) for idx in boundary]}
    if support is not None:
        ss={k:q.reindex(a.physical_id).to_numpy() for k,q in support.items()}
        for k,dd in ss.items():
            full[k]=[frozenset().union(*dd[idx]) for idx in boundary]
        cuts['exposure']=[halves(idx,ss['early'],ss['late']) for idx in boundary]
    for name,groups in cuts.items():
        avail=[i for i,xg in enumerate(groups) if xg is not None]
        def half(idx):
            return x[idx].mean(0),d[idx].mean(0),len(idx)
        o=cross(panel,name,full.block.values[avail],[half(groups[i][0]) for i in avail],
                [half(groups[i][1]) for i in avail])
        o['eligible']=len(groups);o['unavailable']=len(groups)-len(avail)
        BOOK['halves'].append(o)
    full['fold']=full.block.map(fold)
    methods=['primary','trim1','buffer','firstRun','network']
    if support is not None:methods.extend(['allVisits','allRuns','allExposures','allNights'])
    C,V,P=evaluate(full,methods)
    for rr in C:BOOK['training'].append(dict(pop=panel,**rr))
    for rr in V:BOOK['scores'].append(dict(pop=panel,**rr))
    private=full.copy()
    private['origin']=a.origin.to_numpy()[sep[pop_g]]
    private['component']=a.component.to_numpy()[sep[pop_g]]
    private=private.drop(columns=['network','first','early','late','night'],errors='ignore')
    private.to_parquet(HERE/(panel+'_fields.parquet'),index=False)
    pub=private.drop(columns=['origin','component','radius'])
    # Primary field means only. Nested samples reported in aggregates.
    if P:pub=pub.merge(pd.concat(P).drop(columns=['block','fold','n']),on='field',how='left',validate='one_to_one')
    pub['pop']=panel
    BOOK['fields'].append(pub)
    log(panel,len(a),len(pub),'fields',round(time.monotonic()-started,2),'s')

def controls():
    cat=Catalogue(ROOT/'v2.27/release.json')
    assert cat.signature==PIN
    a,m=gaia()
    support=get_visits(a,m)
    log('Gaia panel',len(a))
    run_panel('Gaia',a,'DR3',support)
    del support,a
    z=stars(cat)
    for name,tab in z.groupby('use',observed=True):
        assert str(name) in ('HLC','GPS1+','hlc','gps','GPS','S82')
        run_panel(str(name),tab,'stellar')
    del z
    gc.collect()
    f=stationary(cat)
    for key,label in [('matched','XQT'),('fresh_point','Q_test'),('control_point','Q_ctrl'),('strict','galaxy')]:
        run_panel(label,f[f[key]],'zero')
        gc.collect()
    save('field_errors',pd.concat(BOOK.pop('fields'),ignore_index=True))
    for name,items in BOOK.items():save(name,items)
    (PUB/'06_support.json').write_text(json.dumps(clean(EXTRA),indent=2,allow_nan=False))
    log('all panels done')

def verify_private():
    import fields_check
    fields_check.check(PUB)
    a,t=gaia()
    assert a.gid.is_unique and not (a.spec|a.reference_used|a.competition|a.holdout_reference).any()
    fields=pd.read_parquet(HERE/'Gaia_fields.parquet').set_index(['origin','component'])
    cnt=0
    for keys,q in a.groupby(['origin','component'],sort=False,observed=True):
        if len(q)<10:continue
        y=fields.loc[keys]
        center=tuple(k[0] for k in direction(xyz(q.ra,q.dec).mean(0,keepdims=True)))
        z=transport(q.ra,q.dec,center)
        w=np.ones(len(q))/len(q)
        truth=np.einsum('n,nij,nj->i',w,z,q[['TgE','TgN']].to_numpy())
        ext=(z@np.stack(q.Tg).reshape(-1,2,2)@z.transpose(0,2,1)).sum(0)/len(q)**2
        s=group(q,w,center)
        np.testing.assert_allclose(s['motion']-truth,y[['E','N']].values,atol=1e-9)
        for C,tag in [(ext,'X'),(s['independent'],'I'),(s['shared'],'R'),(s['full']+ext,'V')]:
            np.testing.assert_allclose([C[0,0],C[0,1],C[1,1]],y[[tag+t for t in ['EE','EN','NN']]],atol=1e-10)
        cnt+=len(q)
    assert cnt==42534 and len(fields)==221
    x=HERE/'panel.parquet'
    assert sha(x)==json.loads(x.with_suffix('.json').read_bytes())['sha256']
    p=pd.read_parquet(x,columns=['physical_id','passes','strict','r','spec','old','competition','reference_used','role','reserve','trained'])
    assert p.physical_id.is_unique and (p.strict|p.spec).all()
    g=p[p.strict]
    assert g.role.eq('galaxy').all() and not g[['spec','old','competition','reference_used','trained','reserve']].any().any()
    tab=pd.read_csv(PUB/'06_galaxy_selection.csv')
    assert len(g)==tab.parent.sum() and tab.B.sum()==g.passes.eq(127).sum()
    assert tab.without_star.sum()==(g.passes.astype('int64')&123).eq(123).sum()
    receipts={}
    for k,mask in [('galaxy',p.strict),('Q_control',p.spec&p.role.eq('control'))]:
        receipts[k]=int(mask.sum())
    log('private gaia means + 48 draws exact / strict identities',cnt,len(g))

if __name__=='__main__':
    assert __debug__ and os.environ.get('SLURM_JOB_ID')
    os.umask(0o077)
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    PUB.mkdir(exist_ok=True);HERE.mkdir(exist_ok=True)
    if sys.argv[1:]==['verify']:verify_private()
    elif sys.argv[1:]==['preload']:
        cat=Catalogue(ROOT/'v2.27/release.json')
        log('stars',len(stars(cat)))
    else:controls()
