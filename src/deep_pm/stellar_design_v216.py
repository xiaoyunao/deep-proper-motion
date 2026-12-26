"""Observation-only registration, reusing the v2.13 matched-visit extractor."""
from .stellar_intake_v215 import (O, B, W, V, BASE, Path, pd, np, key, os, read_summary, save_json,
    digest, gps_registration, ThreadPoolExecutor, data, phot, model, additional)
from . import stellar_cluster_v216 as cluster
import sys
D=B/'v2.16'
OUT=D/'new'
def register():
    c=cluster.preflight(B)
    z=cluster.frozen(B)
    z.to_parquet(OUT/'private_cluster.parquet',index=False)
    print('cluster',len(z),c['fields'],flush=True)
    reg=read_summary(B/'v2.4/joint/registration/private_full_coordinate_plan.json')['cores']
    by={r['core']:r for r in reg}
    previous=set().union(*(read_summary(b/'private_selection.json')['entries'] for b in (W,V,O/'expanded')))
    old=set().union(*(read_summary(B/f'v2.{i}/private_visit_design.json')['origins'] for i in (9,10,11,12)))
    available=set(by)-previous-set(c['entries'])
    fresh=available-old
    hlc={p.stem for p in (B/'v2.5/private_s82_exit').glob('*.parquet')}&available
    gps={e['core'] for e in gps_registration(B,reg)[2]}&available
    order=lambda n:key('v216:'+n)
    names=sorted((set(sorted(fresh,key=order)[:850])|hlc|gps),key=order)
    hist=pd.read_parquet(O/'expanded/private_join.parquet',columns=['group','night']).drop_duplicates()
    early={s.rsplit(':',1)[0] for s in hist.group if s.startswith('SDSS:')}
    late=set(hist.night)
    def inspect(n):
        p=B/'v2.6/visits'/(n+'.parquet')
        src=Path(by[n]['source'])
        raw=src/'detections.csv'
        if not (p.is_file() and raw.is_file() and (B/'v2.12/production/delta'/p.name).is_file()):return
        size=raw.stat().st_size
        if size>850000000:return
        m=pd.read_parquet(p,columns=['reference','is_holdout','survey','group','observation_time'],use_threads=False)
        t=m[~m.is_holdout]
        v=t[t.survey.eq('NSC')]
        sd=t[t.survey.eq('SDSS')]
        if not len(sd) or v.reference.nunique()<30:return
        nights=set(np.floor(v.observation_time).astype(int))
        runs={s.rsplit(':',1)[0] for s in sd.group}
        return dict(name=n,roles=[k for k,s in [('fresh',fresh),('hlc',hlc),('gps',gps)] if n in s],
            size=size,groups=v.group.nunique(),nights=len(nights),different=not bool(runs&early or nights&late),
            support=float((t.groupby('group').reference.nunique()>=12).mean()),csv=(src/'validation/gaia.csv').is_file())
    with ThreadPoolExecutor(14) as pool:rows=[x for x in pool.map(inspect,names) if x]
    chosen={}
    counts={}
    for tag,n in [('hlc',14),('gps',12),('fresh',64)]:
        pick=[x for x in rows if tag in x['roles'] and x['name'] not in chosen]
        counts[tag]=len(pick)
        pick.sort(key=lambda x:(not x['different'],x['nights']<2,order(x['name'])))
        chosen.update({x['name']:x for x in pick[:n]})
    assert chosen and not set(chosen)&previous
    chosen.update(c['entries'])
    print('selection',counts,len(chosen),sum(x['size'] for x in chosen.values()),flush=True)
    save_json(D/'footprint.json',model.clean(dict(fields=c['fields'],candidates=counts,blocks=len(chosen),
        cluster=len(z),cluster_blocks=len(c['entries']),cluster_sha=digest(OUT/'private_cluster.parquet'))))
    save_json(OUT/'private_selection.json',model.clean(dict(entries=chosen,anchor=BASE,counts=counts,code=digest(Path(__file__)))))

def run():
    assert os.getenv('SLURM_JOB_ID') and digest(B/'v2.12/release.json')==BASE
    OUT.mkdir(exist_ok=True)
    if not (OUT/'private_selection.json').exists():register()
    if 'select' in sys.argv:return
    data.W=phot.W=model.W=OUT
    data.D=phot.D=OUT/'visits'
    phot.CACHE=model.CACHE=OUT/'native'
    model.GPATH=OUT/'private_join.parquet'
    if not (OUT/'private_truth.parquet').exists():
        data.EXTRA_MATCH=additional
        data.LIMITS={'QSO':999999,'old':0,'HLC':2000,'GPS1+':3000,'Gaia':1800,'NSConly':0,'noSDSS':0,'other':0}
        cluster.inject(data,pd.read_parquet(OUT/'private_cluster.parquet'))
        data.run()
    phot.REF_DIVISOR=1
    phot.run()
    t=model.load()
    g=t.groupby('sample').sid.agg(['size','nunique'])
    save_json(D/'intake.json',model.clean(dict(rows=len(t),samples=g.to_dict('index'),sha=digest(model.GPATH),
        selection=digest(OUT/'private_selection.json'),blocks=t.origin.nunique(),base=BASE)))
if __name__=='__main__':run()
