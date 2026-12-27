from .stellar_lock_v222 import *
from .chromatic_visits_v29 import native
from scipy.spatial import cKDTree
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

    pool=sorted(set(old.prod.OWN['origins'])-fields,key=key)
    def probe(n):
        p=B/'v2.6/visits'/(n+'.parquet')
        if not p.exists():return 'missing'
        v=pd.read_parquet(p,columns=['group'],use_threads=False)
        ids=set(v.group.unique())
        if not any(s.startswith('SDSS:') and s.rsplit(':',1)[0] not in seen for s in ids):return 'early'
        if not (ids&b-exp):return 'exposure'
        w=pd.read_parquet(p,columns=['survey','instrument','group','observation_time'],use_threads=False)
        l=w[w.survey.eq('NSC')&~w.group.isin(exp)].drop_duplicates('group')
        t=observing_night(l.assign(exposure_id=l.group))
        if not (~t.isin(night)&t.notna()).any():return 'night'
        return 'possible'
    fn=D/'private_screen.json'
    if fn.exists():d=read_summary(fn)
    else:
        with ThreadPoolExecutor(10) as ex:d=dict(zip(pool,ex.map(probe,pool)))
        save_json(fn,d)
    z['filters']=pd.Series(list(d.values())).value_counts().to_dict()
    print(z['filters'],flush=True)
    tab=pd.read_parquet(B/'v2.9/adopted/v2.8/adoption/science/private_spectra.parquet',columns=['external','q','valid'])
    tab=tab[tab.valid].dropna().drop_duplicates('external',keep=False).drop_duplicates('q',keep=False)
    ids=set(tab.external)
    def check(n):
        src=Path(old.prod.REG[n]['source'])
        p=B/'v2.7/main-production/origins'/(n+'.parquet')
        if not p.exists() or not (src/'detections.csv').exists():return {'missing':1}
        t=pd.read_parquet(p,columns=['physical_id','fit_ids','r','mode'],filters=[('status','=','finite')],use_threads=False)
        t=t[t.physical_id.isin(ids)&t['mode'].str.startswith('joint')&t.r.ge(21)&t.r.lt(23)]
        out={}
        if not len(t):return {}
        u=t.explode('fit_ids').rename(columns={'fit_ids':'detection_id'})
        x=native(src,old.prod.REG[n],set(u.detection_id),indexed=True)
        u=u.merge(x[['detection_id','exposure_id','instrument','survey','observation_time']],validate='1:1')
        sd=u.survey.eq('SDSS')
        oldrun=u.exposure_id[sd].isin(seen).groupby(u.physical_id).any()
        oldexp=u.exposure_id[~sd].isin(exp).groupby(u.physical_id).any()
        oldnight=observing_night(u[~sd]).fillna('missing').isin(night|{'missing'}).groupby(u.physical_id).any()
        for l in (21,22):
            a=t[t.r.ge(l)&t.r.lt(l+1)].physical_id
            out[str(l)]=[len(a)]
            for b0 in [oldrun,oldexp,oldnight]:
                a=a[~a.map(b0).fillna(True).astype(bool)]
                out[str(l)].append(len(a))
        return out
    with ThreadPoolExecutor(6) as ex:res=list(ex.map(check,[n for n in pool if d[n]=='possible']))
    z['candidates']={l:np.array([q.get(l,[0]*4) for q in res]).sum(0) for l in ('21','22')}
    z['blocks']={l:sum(q.get(l,[0]*4)[-1]>0 for q in res) for l in ('21','22')}
    z['missing']=sum(q.get('missing',0) for q in res)
    z['sha']=digest(fn)
    save_json(D/'scope.json',clean(z))
if __name__=='__main__':
    old.prod.setup(B)
    eligibility()
