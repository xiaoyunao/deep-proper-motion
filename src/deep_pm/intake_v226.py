"""Batch retrieval. No matching to predicted positions or selection on motion."""
from .roster_v226 import *
from . import unified_sources_v212 as prod,unified_fit_v212 as fit
from .accept_members_v223 import native,raw_errors,visits,DETECTION_COLUMNS
from .catalogue_v223 import ORIG,verified
from . import field_v226 as grid
from multiprocessing import get_context
from time import monotonic as clock
import resource
N=int(os.getenv('NCPU','1'))
def trace(*a):print(round(clock(),1),*a,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)

def expanded(block,raw):
    groups,models,model,_,_=prod.CTX
    v=fit.visits(block,raw)
    a=fit.geometry(v,groups,models)
    if not a.night.notna().all():
        from .unified_selection_v27 import observing_night
        h=a.night.isna()
        trace('site unavailable',a.loc[h,['instrument','kind','exposure_id']].head(3))
        b=a[h].copy()
        b['instrument']=b.exposure_id.str.extract('(?i)(c4d|k4m|ksb)',expand=False)
        a.loc[h,'night']=observing_night(b)
    assert a.detection_id.is_unique, a[a.detection_id.duplicated()].head()
    assert a.group.tolist()==block.groups.explode().tolist()
    if 'gi' not in a:
        a=a.join(fit.measured_colours(a.detection_id[a.survey.eq('SDSS')],fit.SDSS),on='detection_id')
    a['obs_gi']=a.groupby('physical_id',sort=False).gi.transform('median')
    g=a.var_gi.groupby(a.physical_id,sort=False)
    n=g.transform('count')
    a['p22']=g.transform('sum')*np.where(n>2,np.pi/2,1)/n.where(n>0)**2
    a=fit.support(a)
    assert np.array_equal(a.pointlike,block.pointlike.repeat(block.fit_ids.map(len)).to_numpy())
    a['flag_type']=a.quality_flags.map(lambda x:type(x).__name__)
    a['quality_flags']=a.quality_flags.astype(str)
    return a['physical_id detection_id quality_flags flag_type ra_deg dec_deg observation_time time_scale sigma_east_mas sigma_north_mas survey exposure_id detector_id instrument group kind component gi0 night cx cy pointlike chrom geom magok ze zn dm dc p22 magnitude_error_median r obs_gi'.split()].copy()

def sparse(src,e,ids):
    """Signed CSV, first three fields are unquoted identifiers. Parse selected rows with the original dtypes."""
    from io import BytesIO
    marker=verified(src/'run_manifest.json',e['source_receipt_sha256'])
    expected={k:v for h in read_summary(marker)['stages'].values() if h[-1]['state']=='completed'
             for k,v in h[-1]['outputs'].items()}
    want={i.encode() for i in ids}
    state=hashlib.sha256()
    with open(src/'detections.csv','rb',buffering=4*1024**2) as f:
        head=f.readline()
        if not head.startswith(b'survey,release,detection_id,'):return native(src,e,ids,indexed=True)
        state.update(head)
        buf=BytesIO();buf.write(head)
        while True:
            block=f.readlines(4*1024**2)
            if not block:break
            state.update(b''.join(block))
            for row in block:
                fields=row.split(b',',3)
                if len(fields)==4 and fields[2] in want:buf.write(row)
    assert state.hexdigest()==expected['detections.csv']
    buf.seek(0)
    cols=set(DETECTION_COLUMNS)|{'x','y','fwhm','airmass','color','psf_ri'}
    a=pd.read_csv(buf,usecols=lambda c:c in cols,dtype={'exposure_id':str,'detector_id':str},low_memory=False)
    if set(a.detection_id)!=ids:return native(src,e,ids,indexed=True)
    raw_errors(a,src)
    return a

def recover(item):
    origin,f=item
    start=clock()
    file=PER/ (hashlib.sha256(('v1/'+origin+'/'+','.join(map(str,f.physical_id))).encode()).hexdigest()+'.parquet')
    if file.is_file():
        return pd.read_parquet(file,use_threads=False),(origin,len(f),0,0,0,0)
    e=prod.REG[origin]
    p=B/ORIG/(origin+'.parquet')
    verified(p,FILES[ORIG+'/'+p.name])
    tab=pd.read_parquet(p,columns=['physical_id','fit_ids','groups','magnitude_error_median'],filters=[('physical_id','in',list(f.physical_id))],use_threads=False)
    q=f.merge(tab,on='physical_id',validate='one_to_one')
    assert len(f)==len(q)
    src=Path(e['source'])
    ids=set(q.fit_ids.explode())
    raw=sparse(src,e,ids)
    a=expanded(q,raw.set_index('detection_id'))
    pack(a,file)
    return a,(origin,len(f),len(a),p.stat().st_size+(src/'detections.csv').stat().st_size,clock()-start,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
def amended(cat,f):
    db=cat.db
    groups=[]
    for i in range(0,len(f),450):
        z=cat.details(f.iloc[i:i+450].assign(status='finite'))
        groups.append(z)
    q=pd.concat(groups,ignore_index=True)
    db.register('wanted226',q[['fit_ids']].explode('fit_ids').rename(columns={'fit_ids':'detection_id'}))
    paths=[str(B/k/'native/*.parquet') for k in ('v2.8/adoption',AMEND)]
    db.read_parquet(paths,union_by_name=True).create_view('motion226',replace=True)
    cols=','.join('v.'+k for k in DETECTION_COLUMNS)
    raw=db.sql(f"""select distinct on(detection_id) {cols},v.origin from motion226 v
        semi join wanted226 using(detection_id) order by detection_id,v.origin""").df()
    for name,g in raw.groupby('origin'):
        u=g.copy()
        raw_errors(u,Path(prod.REG[name]['source']))
        for k in ('sigma_east_mas','sigma_north_mas'):raw.loc[g.index,k]=u[k]
    return pd.concat([expanded(x,raw.set_index('detection_id')) for _,x in q.groupby('component')],ignore_index=True)
def collect(f,out,parity=False):
    global FILES,PER
    PER=D/"byorigin"
    PER.mkdir(exist_ok=True)
    with Catalogue(W/'release.json') as cat:FILES=cat.files
    rows=[];measure=[]
    tasks=list(f[f.key_id>=0].groupby('origin'))
    tasks.sort(key=lambda z: -(Path(prod.REG[z[0]]['source'])/'detections.csv').stat().st_size)
    with get_context('fork').Pool(min(len(tasks),N)) as pool:
        for a,b in pool.imap_unordered(recover,tasks):
            rows.append(a);measure.append(b)
            if len(rows)%100==0:trace('origins',len(rows))
    with Catalogue(W/'release.json') as cat:
        if f.key_id.lt(0).any():rows.append(amended(cat,f[f.key_id<0]))
        g=pd.concat(rows,ignore_index=True)
        assert g.detection_id.is_unique and set(g.physical_id)==set(f.physical_id)
        if parity:
            q=f.groupby(f.key_id.lt(0)).head(1).assign(status='finite')
            probe=visits(cat,cat.details(q))
            a=g.set_index('detection_id').loc[probe.detection_id]
            for k in 'physical_id ra_deg dec_deg observation_time sigma_east_mas sigma_north_mas'.split():
                np.testing.assert_array_equal(probe[k].to_numpy(),a[k].to_numpy())
    rec=pd.DataFrame(measure,columns='origin n visits size time rss'.split())
    trace('visit panel',len(g),rec.describe())
    return g,dict(panel=pack(g,out/'visits.parquet'),cost=pack(rec,out/'cost.parquet'),visits=len(g),
          bytes=int(rec['size'].sum()),workers=rec.iloc[:,1:].quantile([.5,.95,1]).to_dict(),revised=int(f.key_id.lt(0).sum()))

def addstars(f,limit=24):
    origins=f[['origin']].drop_duplicates()
    with Catalogue(W/'release.json') as cat:
        db=cat.db
        db.register('sample_origins',origins)
        # One projected pass over the private source index. Do not read the PM columns.
        db.execute(f"""create temp table pool as
            select physical_id,origin,r,sdss_runs,nsc_nights,cam,passes,pointlike,component,key_id,obs_gi,span_years,
            ra_deg,dec_deg,high_quality,star,hash(physical_id,226) h
            from quality semi join sample_origins using(origin)
            where primary_sample and status='finite' and not reference_used and not competition and not held
            and not holdout_reference and r>=18 and r<23 and sd6 and pointlike and star>=0.8 and hash(physical_id,226)%20=1""")
        u=db.sql(f"""select * exclude(h) from pool anti join read_parquet('{A}/private_index.parquet') using(physical_id)
          qualify row_number() over(partition by origin,sdss_runs>1,
              case when obs_gi is null then -1 when r<21 then 0 else floor(r)-20 end order by h)<={limit}
          order by origin,physical_id""").df()
        u['role']='star'
        u['spec']=False
        u['fold']=u.origin.map(f.groupby('origin').fold.first())
    trace('stars',len(u))
    return pd.concat([f,u],ignore_index=True)

def fields(out,g):
    grid.D=out
    trace('components',g.component.value_counts())
    result={}
    for k,t in g.groupby('component'):
        s=clock()
        dest=out/f'component_{k}.json'
        sig=hashlib.sha256(pd.util.hash_pandas_object(t[['group','ra_deg','dec_deg','gi0']],index=False).values.tobytes()).hexdigest()
        flag=dest.with_suffix('.bound')
        if flag.exists() and flag.read_text()==sig:
            result[k]=read_summary(dest)
        else:
            result[k]=grid.component(k,t)
            flag.write_text(sig)
        trace('component',k,clock()-s)
    return result
def lookup(out,k,v):
    path=out/f'component_{k}.json'
    files=[out/f'private_{k}_{a}.npy' for a in ('keys','nodes','support')]
    m=read_summary(path)
    assert list(map(digest,files))==m['sha']+[m['support']]
    keys,z,s=[np.load(p,mmap_mode='r') for p in files]
    coord=v.ra_deg.to_numpy(),v.dec_deg.to_numpy(),v.gi0.to_numpy(int)
    info=sum(w[:,None]*s[np.searchsorted(keys,q)] for q,w in grid.corners(*coord))
    return grid.interpolate(*coord,keys,z),info
def record(out,f,g,metrics):
    metrics.update(n=len(f),origins=f.origin.nunique(),targets=pack(f,out/'roles.parquet'))
    save_json(out/'read.json',clean(metrics))
    trace('ingested',len(f),len(g))

def design():
    m=read_summary(P/'roster.json')
    u=pd.read_parquet(verified(D/'order.parquet',m['order']))
    # No pilot source contributes. Saturate sparse cells, otherwise use seeded cluster draws.
    u=u[~u.origin.isin(pd.read_parquet(D/'pilot/roles.parquet').origin)].copy()
    u['tier']=pd.cut(u.dark,[-1,2,6,10,1e9],labels=False)
    strata=['fold','density','stripe','tier']
    h=u.groupby(strata)
    u['size']=h.origin.transform('size')
    u['rank']=h.cumcount()+1
    goal=np.where(u.tier==3,1,np.where(u.tier==2,.12,np.where(u.tier==1,.026,.010)))
    u['take']=np.ceil(u['size']*goal).astype(int)
    u['prob']=u['take']/u['size']
    u['chosen']=u['rank']<=u['take']
    u['batch']=u['key'].str.slice(6,14).map(lambda s:int(s,16)%4)
    # Reserve distinct sky cells for variance training/decision.
    trace('metadata',u.groupby('chosen')[['dark','bright','n']].sum(),u.chosen.sum())
    return u

def study(extra=False):
    check()
    out=D/('extra' if extra else 'study')
    out.mkdir(exist_ok=True)
    if not (out/'sample.json').exists():
        u=design()
        if extra:
            old=u.chosen.copy()
            u['take']=np.minimum(u['size'],u['take']+np.ceil(.078*u['size']).astype(int))
            u['prob']=u['take']/u['size']
            u['chosen']=(u['rank']<=u['take'])&~old
            u['batch']+=4
        frame=pack(u,out/'allocation.parquet')
        chosen=u[u.chosen]
        f=pd.read_parquet(D/'parent.parquet',filters=[('origin','in',chosen.origin.tolist())])
        assert f.physical_id.is_unique
        f=f.sort_values('physical_id')
        # Keep test, control and pointlike as distinct strata, without using any new fit.
        key=['origin','role','pointlike',np.floor(2*f.r)]
        f['within']=pd.util.hash_pandas_object(f.physical_id,index=False)
        f=f.sort_values('within')
        h=f.groupby(key)
        f['rank']=h.cumcount()+1
        lim=np.where(f.role.eq('galaxy'),3,np.where(f.role.eq('dev'),4,np.where(f.role.eq('control'),10,1e8)))
        f['pi_in']=np.minimum(1,lim/h.r.transform('size'))
        f=f[f['rank']<=lim].copy()
        f=addstars(f,6)
        f=f.merge(chosen[['origin','prob','batch','stripe','density','tier']],on='origin',validate='many_to_one')
        f['ip']=1/(f.prob*f.pi_in.fillna(1))
        import healpy as hp
        f['cell']=hp.ang2pix(32,f.ra_deg,f.dec_deg,lonlat=True)
        f['coarse']=hp.ang2pix(8,f.ra_deg,f.dec_deg,lonlat=True)
        f['stage']=f.role
        f.loc[f.role.isin(['dev','star']),'stage']=f.origin.map(chosen.set_index('origin').key.map(
          lambda s:['learn','decide','stars','stars'][int(s[14:22],16)%4]))
        f.loc[(f.stage=='stars')&(f.role=='dev'),'stage']='spare'
        f=f.sort_values(['batch','origin','physical_id']).reset_index(drop=True)
        info=dict(allocation=frame,sha=pack(f,out/'population.parquet'),n=len(f),
          counts=f.groupby(['stage','role',np.floor(f.r),f.pointlike]).size().to_dict(),
          strata=u.groupby(['fold','density','stripe','tier']).agg({'chosen':'sum','size':'first','prob':'first','dark':'sum'}).to_dict('index'))
        save_json(out/'sample.json',clean(info))
        seal('extra' if extra else 'sample',info)
    f=pd.read_parquet(verified(out/'population.parquet',read_summary(out/'sample.json')['sha']))
    trace('frozen population',len(f))
    prod.setup(B)
    pending=f[~f.batch.isin([i for i in f.batch.unique() if (out/str(i)/'read.json').exists()])]
    if not len(pending):return
    d=out/'joint'
    d.mkdir(exist_ok=True)
    if not (d/'read.json').exists():
        a,r=collect(pending,d)
        record(d,pending,a,r)
    a=pd.read_parquet(verified(d/'visits.parquet',read_summary(d/'read.json')['panel']))
    for i,q in f.groupby('batch'):
        d=out/str(i)
        d.mkdir(exist_ok=True)
        if not (d/'read.json').exists():
            g=a[a.physical_id.isin(q.physical_id)].copy()
            r=dict(panel=pack(g,d/'visits.parquet'),joint=digest(out/'joint/read.json'),visits=len(g),revised=int(q.key_id.lt(0).sum()))
            record(d,q,g,r)
            seal('read'+str(i),read_summary(d/'read.json'))
            del g
if __name__=='__main__':
    import sys
    study('extra' in sys.argv)
