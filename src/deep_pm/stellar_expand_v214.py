"""Independent area selection using reference support and external coverage only."""
from .stellar_inventory_v213 import (B,W,BASE,Path,key,digest,read_summary,save_json,
    pd,np,os,fits,gps_registration,ThreadPoolExecutor)
from . import stellar_data_v213 as data, stellar_phot_v213 as phot, stellar_model_v213 as model
from .stellar_replay_v214 import V
from functools import lru_cache
from bisect import bisect_left
import sys
def select():
    assert digest(B/'v2.12/release.json')==BASE
    entries=read_summary(B/'v2.4/joint/registration/private_full_coordinate_plan.json')['cores']
    by={e['core']:e for e in entries}
    old=set(read_summary(W/'private_selection.json')['entries'])
    seen=set().union(*(read_summary(B/f'v2.{i}/private_visit_design.json')['origins'] for i in (9,10,11,12)))
    hlc={p.stem for p in (B/'v2.5/private_s82_exit').glob('*.parquet')}
    gps={e['core'] for e in gps_registration(B,entries)[2]}
    order=lambda n:key('v214:'+n)
    scope=set(by)-old
    names=sorted(scope-seen,key=order)[:800]+sorted(scope&hlc)+sorted(set(by)&gps,key=order)
    def inspect(n):
        p=B/'v2.6/visits'/(n+'.parquet')
        q=Path(by[n]['source'])
        if not p.exists() or not (B/'v2.12/production/delta'/p.name).exists():return
        size=(q/'detections.csv').stat().st_size
        if size>2.4e9:return
        m=pd.read_parquet(p,columns=['reference','is_holdout','instrument','band','survey','observation_time','group'],use_threads=False)
        t=m[~m.is_holdout]
        v=t[t.survey.eq('NSC')]
        if v.reference.nunique()<25:return
        rows=t.groupby('group').reference.nunique()
        return dict(name=n,roles=[k for k,s in [('fresh',scope-seen),('hlc',hlc),('gps',gps)] if n in s],
           size=size,sd=int((t.survey=='SDSS').sum()),nights=np.floor(v.observation_time).nunique(),
           support=float((rows>=12).mean()),groups=len(rows),csv=(q/'validation/gaia.csv').exists(),
           counts=(v.instrument.astype(str).replace({'c4d':'DECam','k4m':'Mosaic3','ksb':'90Prime'})+'/'+v.band.astype(str)).value_counts().to_dict())
    with ThreadPoolExecutor(14) as pool:rows=[r for r in pool.map(inspect,dict.fromkeys(names)) if r]
    chosen={}
    for tag,count in [('hlc',56),('gps',38),('fresh',18),('outside',8)]:
        z=[r for r in rows if ((not r['sd']) if tag=='outside' else tag in r['roles'] and r['sd'])]
        z.sort(key=lambda r:(r['name'] in old,-int(10*r['support']),-min(12,r['nights']),order(r['name'])))
        print(tag,len(z),flush=True)
        chosen.update({r['name']:r for r in z[:count]})
    for k in ['90Prime/g','90Prime/r','DECam/VR','DECam/Y','DECam/u','Mosaic3/z']:
        z=[r for r in rows if r['counts'].get(k,0)>40]
        z.sort(key=lambda r:(-min(3500,r['counts'][k]),-r['support'],order(r['name'])))
        chosen.update({r['name']:r for r in z[:10]})
    print('selection',len(chosen),sum(r['size'] for r in chosen.values()),flush=True)
    save_json(V/'private_selection.json',model.clean(dict(entries=chosen,anchor=BASE,code=digest(Path(__file__)))))
def additional(t,spec):
    import healpy
    coords=t.dropna(subset=['jra','jdec'])
    # Very short arcs can extrapolate across the sky. Limit Gaia IO only,
    # never remove the ground source from the catalogue or its comparisons.
    from .production_science_v27 import inside
    coords=coords[inside(coords.jra.to_numpy(),coords.jdec.to_numpy(),spec,halo=.05)]
    if not len(coords):return
    pix=healpy.ang2pix(256,coords.jra,coords.jdec,nest=True,lonlat=True)
    pix=np.unique(np.r_[pix,healpy.get_all_neighbours(256,np.unique(pix),nest=True).ravel()])
    paths=sorted(Path('/global/cfs/cdirs/cosmo/data/gaia/dr3/fits').glob('GaiaSource_*.fits'))
    ends=[int(p.stem.split('-')[-1]) for p in paths]
    frames=[]
    for i in sorted({bisect_left(ends,x) for x in pix if x>=0}):
        with fits.open(paths[i],memmap=True) as f:
            d=f[1].data
            ok=np.isin(np.asarray(d['SOURCE_ID'],np.int64)>>43,pix)
            frames.append(pd.DataFrame({col:np.asarray(d[col.upper()][ok],int if col=='source_id' else float)
                    for col in 'source_id ra dec pmra pmdec ruwe phot_g_mean_mag astrometric_params_solved'.split()}))
    data.match(pd.concat(frames,ignore_index=True),t)
def run():
    assert os.environ['SLURM_JOB_ID']
    data.W=phot.W=model.W=V
    data.D=phot.D=V/'visits'
    phot.CACHE=model.CACHE=V/'native'
    model.GPATH=V/'private_join.parquet'
    if not (V/'private_selection.json').exists():select()
    elif 'reselect' in sys.argv:
        assert not data.D.exists()
        (V/'private_first_selection.json').write_bytes((V/'private_selection.json').read_bytes())
        select()
    if 'selection' in sys.argv:return
    if 'resume' in sys.argv:
        # Sign each intake partition independently. Only use after scratch has headroom.
        if not (V/'private_truth.parquet').exists():
            data.EXTRA_MATCH=additional
            data.LIMITS={'QSO':999999,'old':15,'HLC':999999,'GPS1+':999999,'Gaia':2200,'NSConly':140,'noSDSS':100,'other':20}
            data.run()
        phot.REF_DIVISOR=4
        phot.run()
        model.load()
        return
    # Transient intake goes to the node's RAM. Only the joined narrow table persists.
    import tempfile
    tmp=tempfile.TemporaryDirectory(dir=os.environ['TMPDIR'])
    private=Path(tmp.name)
    for name in ['private_selection.json']:
        (private/name).write_bytes((V/name).read_bytes())
    data.W=phot.W=model.W=private
    data.D=phot.D=private/'visits'
    phot.CACHE=model.CACHE=private/'native'
    if not (private/'private_truth.parquet').exists():
        data.EXTRA_MATCH=additional
        data.LIMITS={'QSO':999999,'old':15,'HLC':999999,'GPS1+':999999,'Gaia':2200,'NSConly':140,'noSDSS':100,'other':20}
        data.run()
    phot.REF_DIVISOR=4
    phot.run()
    f=model.load()
    print('complete',len(f),flush=True)
if __name__=='__main__':run()
