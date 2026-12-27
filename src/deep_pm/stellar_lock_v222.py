"""Metadata-only census, plus reconstruction of the missing reference side of B outside."""
from . import stellar_pair_v222 as h,stellar_work_v222 as work
from .stellar_pair_v222 import *
from .stellar_network_v215 import design as gd,exposure_table
from .stellar_lock_v220 import COLS
from .stellar_seal_v219 import HISTORY,OUT
import pyarrow.parquet as pq
import pickle

def eligibility():
    hist=read_summary(B/'v2.19/history.json')
    seen=set();exp=set();night=set();fields=set()
    for i in range(9,13):
        fields.update(read_summary(B/f'v2.{i}/private_visit_design.json')['origins'])
    for d in [*HISTORY,OUT]:
        fields.update(read_summary(d/'private_selection.json')['entries'])
    for p in [B/f'v2.{i}'/('private_pilot.parquet' if i==9 else 'private_confirm.parquet') for i in range(9,13)]+[d/'private_join.parquet' for d in [*HISTORY,OUT]]:
        for batch in pq.ParquetFile(p).iter_batches(columns=['group','night'],batch_size=300000):
            f=batch.to_pandas().drop_duplicates()
            sd=f.group.str.startswith('SDSS:')
            seen.update(f.group[sd].str.rsplit(':',n=1).str[0]);exp.update(f.group[~sd]);night.update(f.night[~sd].dropna())
    a=set();b=set()
    for m in old.prod.CTX[1].values() if isinstance(old.prod.CTX[1],dict) else old.prod.CTX[1]:
        for x in m[1]:
            if x.startswith('SDSS:'):a.add(x.rsplit(':',1)[0])
            else:b.add(x)
    z=dict(history=[len(fields),len(seen),len(exp),len(night)],production=[len(a),len(b)],unused=[len(a-seen),len(b-exp)],
           prior=hist['extended']['QSO'],release=old.BASE)
    # All historical T grids were built from fields in this union.
    z['candidate_support']={}
    from .unified_selection_v27 import observing_night
    from concurrent.futures import ThreadPoolExecutor
    def probe(n):
        p=B/'v2.6/visits'/(n+'.parquet')
        if not p.exists():return 'missing'
        u=pd.read_parquet(p,columns=['survey','group','instrument','observation_time','is_holdout'],use_threads=False)
        v=u[~u.is_holdout].drop_duplicates('group')
        e=v[v.survey.eq('SDSS')]
        if not len(e) or e.group.str.rsplit(':',n=1).str[0].isin(seen).all():return 'early'
        l=v[v.survey.eq('NSC')&~v.group.isin(exp)]
        if not len(l):return 'exposure'
        t=observing_night(l.assign(exposure_id=l.group))
        if not (~t.isin(night)&t.notna()).any():return 'night'
        return 'possible'
    pool=sorted(set(read_summary(B/'v2.12/production/private_owners.json')['origins'])-fields,key=key)
    if a-seen:
        with ThreadPoolExecutor(7) as ex:res=list(ex.map(probe,pool[:1000]))
        z['candidate_support']=pd.Series(res).value_counts().to_dict()
        save_json(D/'private_eligible.json',[n for n,v in zip(pool,res) if v=='possible'])
    z['pool']=len(pool)
    save_json(D/'census.json',clean(z))

def gal(g,k,early):
    if not early.any():
        g=g.copy()
        for col in ['magok','pointlike','geom','chrom']:g[col]=g[col].astype(bool)
        return original(g,k,early)
    m=old.prod.CTX[1][k]
    j=native(g)
    y=(j@g[['e','n']].to_numpy()[...,None])[...,0]
    ix=g.gi0.to_numpy(int)
    direct=gd(g.ra_deg.to_numpy(),g.dec_deg.to_numpy(),g.gi.to_numpy(),ZEN[ix],m[0])
    noise=m[3][ix]+direct[:,None]*COEF[ix,:,None]
    z,w=grid.lookup(g[early],k)
    y[early]-=(j[early]@z[...,None])[...,0]
    noise[early]+=w@j[early].transpose(0,2,1)
    draw=(np.random.default_rng(222+len(g)).normal(size=noise.shape)/np.sqrt(g.q.to_numpy()[:,None,None]))@j.transpose(0,2,1)
    return np.concatenate([y[:,None,:],draw-noise],axis=1)

def side():
    global ZEN,COEF,original
    original=h.inputs
    h.inputs=gal
    f=base.panel('outside')
    assert set(f.component)=={0}
    k=0
    a=OUT/'private_join.parquet'
    assert digest(a)==read_summary(base.D/'lock.json')['sources']['seal'][1]
    stars=pd.read_parquet(a,columns=COLS+['member'],filters=[('origin','in',list(f.origin.unique())),('sample','=','anchor')])
    z=stars.drop_duplicates('sid').set_index('sid')
    ok=z.pointlike&z.chrom&z.magok&z.r.lt(21)&(stars.groupby('sid').size()>=4)&(stars.kind.eq('APO/r').groupby(stars.sid).nunique()==2)
    stars=stars[stars.sid.isin(z.index[ok])&stars.member].copy()
    bad=stars.physical_id.isin(f.physical_id)|stars.detection_id.isin(f.detection_id)|stars.gid.isin(f.gid.dropna().loc[lambda t:t!=''])
    stars=stars[~stars.sid.isin(stars.sid[bad])].copy()
    stars['role']='anchor'
    old.setup_targets(stars)
    m=old.prod.CTX[1][k]
    path=grid.D/'private_0_ref.parquet'
    assert digest(path)==read_summary(grid.D/'field.json')['components']['0']['private_table_sha']
    galdata=pd.read_parquet(path)
    assert (galdata.sid>=0).all()
    photo=B/'v2.10/active/0/sources.parquet'
    assert digest(photo)==read_summary(B/'v2.10/response_0.json')['ticket']['sources']
    gi=pd.read_parquet(photo,columns=['rid','gi']).set_index('rid').gi
    x=exposure_table(B/'v2.10').reindex(m[1])
    ZEN=x[['zx','zy','zz']].fillna(0.).to_numpy(float)
    COEF=np.zeros((len(x),48))
    model=old.prod.CTX[2]
    for i,(kind,term,role) in enumerate(model['terms']):
        if role=='galaxy':COEF[x.kind.eq(kind)]=np.asarray(model['reference_shift'])[:,i]
    galdata['group']=galdata.group.astype(object)
    info=[]
    for o,u in f.groupby('origin'):
        s=stars[stars.origin==o].copy()
        a=s.drop_duplicates('sid')
        s=s[s.sid.isin(a.iloc[np.argsort(pd.util.hash_pandas_object(a.physical_id,index=False).values)[:240]].sid)].copy()
        if not len(s):continue
        spec=old.prod.REG[o]['spec']
        d=galdata
        r=d[((d.ra_deg-spec['ra'][0])%360<((spec['ra'][1]-spec['ra'][0])%360))&d.dec_deg.between(*spec['dec'])]
        r=r[r.group.isin(s.group.unique())]
        ids=r.groupby('sid').group.nunique()
        r=r[r.sid.isin(sorted(ids.index[ids>=2],key=key)[:350])].copy()
        if not len(r):continue
        r['role']='ref';r['component']=k
        r['gi']=r.sid.map(gi)
        r['sid']=-1-r.sid
        r['gi0']=m[1].get_indexer(r.group)
        r['kind']=r.group.map(s.groupby('group').kind.first())
        r['observation_time']=r.group.map(s.groupby('group').observation_time.mean())
        r['sigma_east_mas']=r['sigma_north_mas']=np.sqrt(np.maximum(0.,1/r.q-2500))
        w=pd.concat([s,r],ignore_index=True)
        net,q=network(w,k)
        path=work.saved(o,k)
        path.write_bytes(pickle.dumps(net))
        q.update(sha=digest(path),stars=sign(s[['physical_id','detection_id']]),ref=sign(r[['sid','group']]))
        info.append(q)
        print(len(info),len(net[1]),q['fail'],flush=True)
    save_json(D/'side.json',clean(dict(blocks=info,stars=len(stars),removed=bad.sum())))
if __name__=='__main__':
    for name in sys.argv[1:]:
        if name=="identity":
            from .stellar_identity_v222 import run
            run()
        if name=='scope':
            from .stellar_scope_v222 import eligibility as screen
            old.prod.setup(B);screen()
        if name=='census':
            old.prod.setup(B)
            eligibility()
        if name=='side':side()
        if name=='outside':work.run(name)
