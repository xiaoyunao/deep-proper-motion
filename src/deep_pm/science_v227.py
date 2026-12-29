"""Only after the regional signature. Conditional validation, no updates."""
from .count_v227 import *
from .score_v227 import score,_bind
from .catalogue_v227 import Catalogue as Product,candidates
from .produce_v227 import r,ROOT,grid,check_match,certify,receipt
from .split_v227 import sample,report
import sys,gc
import pyarrow.parquet as pq

def all_rows(cat):
    keys='physical_id origin r obs_gi ra_deg dec_deg pointlike passes competition reference_used holdout_reference held sd6 star run sdss_runs nsc_nights span_years pm_e pm_n E N ve vn en lever status key_id historical_role spec nfit edge runs nights baseline'.split()
    return pd.concat(cat.iter_parts(columns=keys),ignore_index=True)
def score_main():
    guard()
    cat=Product(U/'release.json')
    a=all_rows(cat)
    delta=(a.baseline-a.span_years).abs()
    parity={'nights':int(a.nights.ne(a.nsc_nights).sum()),'span_over_1e-6yr':int((delta>1.e-6).sum()),'max_abs_years':float(delta.max())}
    a['nsc_nights']=a.nights
    a['span_years']=a.baseline
    ans=score(a,B)
    ans['vs_parent']=parity
    assert ans['n']==cat.meta['n']==ans['solved']
    ans.update(release=cat.signature)
    write('score',ans)
    print('score',ans['flow'],flush=True)

def loadnodes(cat,v):
    co=v.ra_deg.values,v.dec_deg.values,v.gi0.to_numpy(int)
    keys=np.unique(np.concatenate([k for k,_ in grid.corners(*co)]))
    z=np.zeros((len(keys),49,2),'f4')
    s=np.zeros((len(keys),4))
    done=np.zeros(len(keys),bool)
    def add(row):
        k,a,b=row
        i=np.minimum(len(k)-1,np.searchsorted(k,keys))
        take=k[i]==keys
        if (done&take).any():
            np.testing.assert_allclose(z[take&done],a[i[take&done]],rtol=1e-5,atol=1e-5)
        z[take]=a[i[take]];s[take]=b[i[take]]
        done[take]=True
    add(r.CACHE[0])
    for name,h in cat.meta['batches'].items():
        d=ROOT/name
        rec=read_summary(verified(d/'complete.json',h))
        if rec['network']:
            m=read_summary(verified(d/'component_0.json',rec['network']))
            add([np.load(verified(d/f'private_0_{key}.npy',sig),mmap_mode='r')
                 for key,sig in zip(['keys','nodes','support'],m['sha']+[m['support']])])
    assert done.all()
    r.CACHE[0]=(keys,z,s)
    return len(keys)

def validate():
    guard()
    cat=Product(U/'release.json')
    r.base()
    rows=all_rows(cat)
    assert rows.physical_id.is_unique and len(rows)==cat.meta['n']
    assert set(rows.partition)==set(cat.records)
    lab,sig=_bind(rows,B)
    assert np.array_equal(lab.spec,rows.spec)
    eligible=candidates(rows)&~rows.spec
    q=~rows.competition & ~rows.reference_used & lab.spec & lab.role.eq('test') & rows.pointlike & ~lab.trained & ~lab.reserve & ~lab.seen25 & ~lab.seen26
    rows['kind_target']=np.select([x.fillna(False).to_numpy(bool) for x in (eligible,q)],['star','qso'],default='other')
    u=rows[rows.kind_target.ne('other')&rows.r.ge(21)&rows.r.lt(23)].copy()
    u['half']=np.floor(2*u.r)/2
    u['h']=[hashlib.sha256(('227/'+str(i)).encode()).digest() for i in u.physical_id]
    grp=u.sort_values('h').groupby(['kind_target','half',u.runs.gt(1)])
    selected=grp.head(384).copy()
    counts=[[*k,len(frame),min(384,len(frame))] for k,frame in grp]
    selected['inv_pi']=grp.physical_id.transform('size').reindex(selected.index)/selected.groupby(['kind_target','half',selected.runs.gt(1)]).physical_id.transform('size')
    np.testing.assert_allclose(selected.inv_pi.sum(),len(u))
    # Separate role and outcome-independent stress checks from performance estimates.
    extra=pd.concat([rows.groupby(['partition',rows.key_id.lt(0),'status','edge']).head(1),
        rows.nlargest(8,'nfit'),rows[rows.obs_gi.isna()].head(10),rows[rows.ve+rows.vn>200].head(20)])
    ids=set(extra.physical_id)|set(selected.physical_id)
    parts={}
    def metrics(group):
        return dict(scans=len(group[0]),exposures=len(group[1]),nights=len(group[2]),origins=len(group[3]),**group[4])
    rec={};a=[];b=[];runs=set();ns=set();exp=set()
    for name,p in cat.records.items():
        path=cat.bound(name)
        d=path.parent
        part=parts.setdefault(name.split('-')[0],[set(),set(),set(),set(),dict(response=0,plain=0,visits_bytes=0,b_visits=0,c_visits=0)])
        tb=pq.ParquetFile(path).metadata
        for i in range(tb.num_row_groups):
            h=tb.row_group(i)
            for j in range(h.num_columns):
                col=h.column(j)
                if col.path_in_schema.split('.')[0]=='response':
                    part[4]['response']+=col.total_compressed_size
                    part[4]['plain']+=col.total_uncompressed_size
        g=pd.read_parquet(path)
        part[4]['b_visits']+=int(g.nfit[g.layer_b].sum())
        part[4]['c_visits']+=int(g.nfit[g.layer_c].sum())
        part[4]['visits_bytes']+=(d/'visits.parquet').stat().st_size
        part[3].update(g.origin.unique())
        print('audit',name,len(g),flush=True)
        certify(g)
        assert g.physical_id.is_unique and (g.layer_b==g.passes.eq(127)).all()
        assert (g.layer_c==(g.layer_b&g.r.ge(21)&g.r.lt(23))).all()
        assert len(g)==p['n']
        m=read_summary(verified(d/'read.json',p['input']))
        v=pd.read_parquet(verified(d/'visits.parquet',m['panel']))
        assert v.detection_id.is_unique and len(v)==p['visits']
        counts2=v.groupby('physical_id',sort=False).size().reindex(g.physical_id)
        np.testing.assert_array_equal(counts2.values,g.nfit)
        early=v.survey.eq('SDSS')
        part[0].update(t.rsplit(':',1)[0] for t in v.group[early].unique())
        part[1].update(v.exposure_id[~early].unique())
        part[2].update(v.night[~early].unique())
        runs.update(part[0])
        ns.update(v.night[~early].unique());exp.update(v.exposure_id[~early].unique())
        a.append(g[g.physical_id.isin(ids)].copy())
        b.append(v[v.physical_id.isin(ids)].copy())
        rec[name]=[len(g),len(v),len(a[-1]),int(g.key_id.lt(0).sum()),int(g.edge.sum()),int(g.status.ne('processed').sum())]
        del v,g
    g=pd.concat(a,ignore_index=True)
    v=pd.concat(b,ignore_index=True)
    assert set(g.physical_id)==ids and v.detection_id.is_unique
    fingerprint=v.groupby('physical_id',sort=False).detection_id.apply(lambda x:hashlib.sha256('\n'.join(x).encode()).hexdigest())
    assert np.array_equal(g.member_sha,fingerprint.reindex(g.physical_id))
    nodes=loadnodes(cat,v)
    law=read('v226_error')['law']
    replay,h,d,l=sample(v,law,int(os.environ['NCPU'])-2)
    check_match(replay,g)
    delta={}
    for k in ['cov','response','parts','photo']:
        x=np.stack(replay[k]);y=np.stack(g.set_index('physical_id').loc[replay.physical_id,k])
        np.testing.assert_allclose(x,y,atol=1e-5 if k=='response' else 1e-6,rtol=1e-5 if k=='response' else 1e-7)
        delta[k]=np.max(abs(x-y))
    # Use the original v2.23 reader and both physical input paths.
    with Catalogue(W/'release.json') as old:
        from .accept_members_v223 import visits
        u=g.groupby(g.key_id.lt(0)).head(2).copy()
        u.status='finite'
        chk=visits(old,old.details(u[['physical_id','origin','key_id','component','status']]))
        raw=v.set_index('detection_id').loc[chk.detection_id]
        for k in 'physical_id ra_deg dec_deg observation_time sigma_east_mas sigma_north_mas'.split():
            np.testing.assert_array_equal(chk[k].values,raw[k].values)
    # Damaged synthetic copy must fail before a parquet reader accepts it.
    from tempfile import TemporaryDirectory
    import shutil
    with TemporaryDirectory(dir=os.environ['TMPDIR']) as tmp:
        tmp=Path(tmp)
        for f in ['release.json','release.sha256']:shutil.copy(U/f,tmp/f)
        key=next(iter(cat.records));test=Product(tmp/'release.json')
        found=tmp/cat.records[key]['path']
        found.parent.mkdir(parents=True)
        shutil.copy(cat.bound(key),found)
        assert test.bound(key)==found
        with found.open('ab') as out:out.write(b'!')
        try:test.bound(key)
        except ValueError:pass
        else:raise AssertionError('accepted changed file')
        shutil.copy(cat.bound(key),found)
        assert test.bound(key)==found
    missing=cat.query(physical_id='not-in-scope-227',columns=['ra'])
    assert missing.status.iat[0]=='not_processed'
    wrap=cat.query(bounds=(355,5,-90,90),columns=['ra'])
    assert len(wrap)==0
    valid=report(replay,d,l,selected)
    check=dict(batches={k:metrics(t) for k,t in parts.items()},high_error=int((g.ve+g.vn>200).sum()),
          split_count=len(d),joint_max=float(d.joint_delta.max()),fallback=int(g.status.ne('processed').sum()),
          revised=int(g.key_id.lt(0).sum()),signature=cat.signature,n=len(rows),details=rec,counts=counts,probe=len(replay),visits=len(v),
          earliest=len(runs),nights=len(ns),exposures=len(exp),delta=delta,knots=nodes,split=valid,negative=True,raw=len(chk))
    write('audit',check)
    print('pass',len(rows),len(replay),delta,flush=True)
if __name__=='__main__':score_main()
