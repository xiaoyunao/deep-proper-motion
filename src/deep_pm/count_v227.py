"""One verified pass per parent bucket. Materialise only the predeclared sky window."""
from .roster_v226 import *
from .catalogue_v223 import verified
from concurrent.futures import ThreadPoolExecutor
import duckdb
U=B/'v2.27'
OUT=U/'public'
META=U/'meta'
cell="(floor(ra_deg%360)::integer+360*least(119,floor(60*(1+sin(radians(dec_deg))))::integer))"
cols='physical_id origin key_id r ra_deg dec_deg pm_e pm_n run passes pointlike competition held holdout_reference reference_used sdss_runs nsc_nights sd6 star component obs_gi span_years bands nfit edge cam high_quality'.split()
def guard():
    check()
    plan=read('v227_plan')
    assert digest(U/'task.md')==plan['task'] and digest(Path('docs/protocol_v227.md'))==plan['protocol']
    for p,h in zip([B/'v2.12/release.json',W/'release.json',D/'solution.json'],plan['anchors']):verified(p,h)
    for s in ('weight','error'):assert digest(P/(s+'.json'))==digest(R/('v226_'+s+'.json'))
    assert (B/'v2.12/production/delta').is_dir()
def order():
    yield 24300
    for i in range(1,13):
        for x,y in ((i,t) for t in range(1-i,i+1)):yield 24300+x+360*y
        for x,y in ((t,i) for t in range(i-1,-i-1,-1)):yield 24300+x+360*y
        for x,y in ((-i,t) for t in range(i-1,-i-1,-1)):yield 24300+x+360*y
        for x,y in ((t,-i) for t in range(1-i,i+1)):yield 24300+x+360*y
def write(name,x):
    p=OUT/(name+'.json')
    tmp=p.with_suffix('.pending')
    save_json(tmp,clean(x));tmp.replace(p)
def count():
    guard(); META.mkdir(exist_ok=True)
    with Catalogue(W/'release.json') as cat:
        manifests=cat.meta['partitions'];files=cat.fileset
    def one(i):
        p=files[i]
        h=manifests[i]['sha']
        assert read_summary(p.with_suffix('.json'))==manifests[i]
        t=META/(p.stem+'.json'); f=t.with_suffix('.parquet')
        if t.exists():
            m=read_summary(t)
            assert h==m['signed'] and digest(f)==m['sha']
            return m
        verified(p,h)
        db=duckdb.connect(config={'threads':2,'memory_limit':'2GB','max_temp_directory_size':'0B'})
        db.read_parquet(str(p)).create_view('q')
        flow=db.sql(f"""select status,mode,scan_zone,count(*) n,count_if(primary_sample) a,
            count_if(primary_sample is distinct from (scan_zone=3 and mode='joint_multi_epoch')) bad,
            count_if(if(key_id<0,32,hash(origin)%32)!={i}) wrong from q group by all""").df()
        assert not flow.wrong.sum() and not flow.bad.sum()
        layers=db.sql("""select component,case when passes<>127 then 'A-B' when r>=21 and r<23 then 'C' else 'B-C' end tier,
            sdss_runs=1 single, key_id<0 amended, count(*) n,sum(nfit) visits,count_if(pointlike) points,
            count_if(obs_gi is null) missing,count_if(competition) conflicts,count_if(reference_used) self_ref,
            count_if(holdout_reference) held_ref,count_if(edge) edges from q where primary_sample group by all""").df()
        tmp=f.with_suffix('.writing')
        db.execute(f"""copy (select {','.join(cols)},{cell} as owner_cell from q where primary_sample
          and ra_deg>=168 and ra_deg<193 and dec_deg>=-5 and dec_deg<=20
          and {cell}//360 between 55 and 79 order by owner_cell,origin,physical_id)
          to '{tmp}' (format parquet,compression zstd,row_group_size 8192)""")
        tmp.replace(f)
        db.close()
        m=dict(signed=h,sha=digest(f),size=p.stat().st_size,flow=flow.to_dict('records'),layers=layers.to_dict('records'))
        save_json(t,clean(m));print('checked',i,flush=True)
        return m
    with ThreadPoolExecutor(int(os.environ['NCPU'])//2) as pool:rows=list(pool.map(one,range(33)))
    def aggregate(name,keys):
        q=pd.DataFrame([v for m in rows for v in m[name]])
        return q.groupby(keys,dropna=False).sum(numeric_only=True).reset_index()
    flow=aggregate('flow',['status','mode','scan_zone'])
    layers=aggregate('layers',['component','tier','single','amended'])
    assert not flow[flow.status!='finite'].a.sum()
    n=layers.groupby('tier').n.sum()
    assert [n.sum(),n['B-C']+n['C'],n['C']]==[262680024,73920227,23542832]
    assert layers[layers.single].n.sum()==149087316 and layers[layers.single&(layers.tier!='A-B')].n.sum()==35465944
    with duckdb.connect() as db:
        db.read_parquet(str(META/'*.parquet')).create_view('u')
        sky=db.sql("""select owner_cell,count(*) n,sum(nfit) visits,count_if(passes=127) b,
            count_if(passes=127 and r>=21 and r<23) c,count_if(key_id<0) revised,count_if(sdss_runs=1) single,
            count(distinct origin) origins from u group by all order by 1""").df()
    refs=[]
    for k in range(4):
        folder=B/f'v2.12/production/reference/component-{k:04d}'
        meta=read_summary(folder.parent.parent/'reference.json')['components'][k]
        assert digest(folder/'adopted.npz')==meta['sha']
        assert digest(folder/'private_numeric_binding.json')==meta['inputs']['numeric_sha256']
        refs.append([k,meta['sha'],meta['inputs']['numeric_sha256'],len(np.load(folder/'names.npy'))])
    assert len(set(order()))==625
    write('parent',dict(bytes=sum(m['size'] for m in rows),references=refs,flow=flow.to_dict('records'),
      layers=layers.to_dict('records'),window=sky.to_dict('records'),order=list(order()),meta=[m['sha'] for m in rows]))
    print('parent complete',n,sky.n.sum(),flush=True)
if __name__=='__main__':count()
