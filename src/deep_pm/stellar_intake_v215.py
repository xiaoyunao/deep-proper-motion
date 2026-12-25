"""Select on the observation design, never on fitted velocities."""
from .stellar_expand_v214 import (B,W,V,BASE,Path,pd,np,key,os,read_summary,save_json,
    digest,gps_registration,ThreadPoolExecutor,data,phot,model,additional)
from . import stellar_expand_v214 as archive
import sys

O=B/'v2.15'
def select(out):
    pilot=out==O
    reg=read_summary(B/'v2.4/joint/registration/private_full_coordinate_plan.json')['cores']
    by={r['core']:r for r in reg}
    previous=set().union(*(read_summary(b/'private_selection.json')['entries'] for b in (W,V)))
    old=set().union(*(read_summary(B/f'v2.{i}/private_visit_design.json')['origins'] for i in (9,10,11,12)))
    fresh=set(by)-previous-old
    hlc={p.stem for p in (B/'v2.5/private_s82_exit').glob('*.parquet')}-previous
    gps={e['core'] for e in gps_registration(B,reg)[2]}-previous
    order=lambda n:key('v215:'+n)
    names=sorted((set(sorted(fresh,key=order)[:1750 if pilot else 1000])|hlc|gps)&set(by),key=order)
    def inspect(n):
        p=B/'v2.6/visits'/(n+'.parquet')
        src=Path(by[n]['source'])
        raw=src/'detections.csv'
        if not (p.is_file() and raw.is_file() and (B/'v2.12/production/delta'/p.name).is_file()):return
        size=raw.stat().st_size
        if size>1.15e9:return
        m=pd.read_parquet(p,columns=['reference','is_holdout','instrument','band','survey','group','observation_time'],use_threads=False)
        t=m[~m.is_holdout] if pilot else m
        late=t[t.instrument.isin(['c4d','DECam'])]
        if not t.survey.eq('SDSS').any() or not len(late):return
        i=late[late.band.eq('i')]
        c=i.groupby('group').reference.nunique()
        nz=late[late.band.eq('z')].reference.nunique()
        threshold=35 if pilot else 8
        if nz<threshold or not (c>=threshold).any():return
        return dict(name=n,roles=[k for k,s in [('fresh',fresh),('hlc',hlc),('gps',gps)] if n in s],
            size=size,groups=len(c),ni=i.reference.nunique(),nz=nz,nights=np.floor(i.observation_time).nunique(),
            support=float((t.groupby('group').reference.nunique()>=12).mean()),csv=(src/'validation/gaia.csv').is_file())
    with ThreadPoolExecutor(16) as pool:rows=[x for x in pool.map(inspect,names) if x]
    chosen=read_summary(O/'private_selection.json')['entries'] if out!=O else {}
    counts={}
    for tag,n in ([('hlc',14),('gps',16),('fresh',60)] if pilot else [('hlc',10),('gps',14),('fresh',54)]):
        pick=[x for x in rows if tag in x['roles'] and x['name'] not in chosen]
        counts[tag]=len(pick)
        pick.sort(key=lambda x:(-min(3,x['nights']),-int(5*x['support']),-min(8,x['groups']),order(x['name'])))
        chosen.update({x['name']:x for x in pick[:n]})
    assert chosen and not set(chosen)&previous
    print('selection',counts,len(chosen),sum(x['size'] for x in chosen.values()),flush=True)
    save_json(out/'private_selection.json',model.clean(dict(entries=chosen,anchor=BASE,counts=counts,code=digest(Path(__file__)))))

def run():
    assert os.getenv('SLURM_JOB_ID') and digest(B/'v2.12/release.json')==BASE
    out=O if 'pilot' in sys.argv else O/'expanded'
    out.mkdir(exist_ok=True)
    if not (out/'private_selection.json').exists():select(out)
    if 'select' in sys.argv:return
    data.W=phot.W=model.W=out
    data.D=phot.D=out/'visits'
    phot.CACHE=model.CACHE=out/'native'
    model.GPATH=out/'private_join.parquet'
    for folder in (() if out==O else ('visits','native')):
        (out/folder).mkdir(exist_ok=True)
        for n in read_summary(O/'private_selection.json')['entries']:
            p=O/folder/(n+'.parquet')
            if p.exists() and p.with_suffix('.json').exists():
                for path in [p,p.with_suffix('.json')]:
                    dest=out/folder/path.name
                    if not dest.exists():dest.symlink_to(path.resolve())
    if not (out/'private_truth.parquet').exists():
        data.EXTRA_MATCH=additional
        data.LIMITS={'QSO':999999,'old':0,'HLC':2000,'GPS1+':3500,'Gaia':1800,'NSConly':0,'noSDSS':0,'other':0}
        data.run()
    phot.REF_DIVISOR=1
    phot.run()
    t=model.load()
    g=t.groupby('sample').sid.agg(['size','nunique'])
    save_json(O/'intake.json',model.clean(dict(rows=len(t),samples=g.to_dict('index'),sha=digest(model.GPATH),
        selection=digest(out/'private_selection.json'),blocks=t.origin.nunique(),base=BASE)))
if __name__=='__main__':run()
