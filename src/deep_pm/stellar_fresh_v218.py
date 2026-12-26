"""v2.18 prespecified new sky and signed visit intake. No residuals in field selection."""
import os
from bisect import bisect_left
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from .stellar_fresh_v217 import B, BASE, OLD, O, key, data, phot, model, additional
from .stellar_inventory_v213 import gps_registration
from .unified_selection_v27 import observing_night
from .io import digest, read_summary, save_json

D = B/'v2.18'
OUT = D/'extra'
HISTORY = (*OLD,B/'v2.17/fresh')
PAIRS = {'GPS1+':'796a66f1d82eacafdba6ce9451602ecc235eac1b0c7f0408b8d94f6b39bde3e8',
         'HLC':'27dbdb40f6aadb881329d50e621388d5ab9f6ee66e147590bedaa7c102b12358'}
LABELS = ['<21','21–22','22–22.5','22.5–23','23–23.5','>=23.5','unknown']
MAX_BYTES = 1_200_000_000
CODE = [digest(Path(m.__file__)) for m in (data,phot,model)] + [digest(Path(__file__))]


def order(n):
    return key('v218:'+n)


def matrix(ground,external):
    """Observed master r by HLC or GPS1+ r. Retain all margins, including absent PM."""
    def bins(x):
        vals = np.asarray(x,dtype=float)
        return np.where(np.isfinite(vals),np.searchsorted([21.,22.,22.5,23.,23.5],vals,side='right'),6)
    h = np.zeros((7,7),dtype=np.int64)
    np.add.at(h,(bins(ground),bins(external)),1)
    return h


def census():
    """Read magnitude, identities and observing mode only. Selection sees no PM or PM errors."""
    assert read_summary(B/'v2.11/external_inputs.json')==PAIRS
    tables, counts = {},{}
    for tag,sha in PAIRS.items():
        p = B/f'v2.11/private_{tag}.parquet'
        assert digest(p)==sha
        t = pd.read_parquet(p,columns=['ground_id','matched','r','observed_r','zone','registered_mode'])
        a = t[t.matched].set_index('ground_id',verify_integrity=True)
        q = a[a.zone.eq(3)&a.registered_mode.eq('joint_multi_epoch')]
        counts[tag] = dict(archive_opportunities=len(t),external_bins=matrix(t.r,t.r).sum(0),
                           matched=matrix(a.observed_r,a.r),joint_multi=matrix(q.observed_r,q.r))
        tables[tag] = q[['observed_r','r']]
    return tables,counts


def history():
    runs,nights,exp = set(),set(),set()
    for root in HISTORY:
        for batch in pq.ParquetFile(root/'private_join.parquet').iter_batches(
                columns=['group','night'],batch_size=500000):
            u = batch.to_pandas().drop_duplicates()
            sd = u.group.str.startswith('SDSS:')
            runs.update(u.group[sd].str.rsplit(':',n=1).str[0])
            nights.update(u.night[~sd].dropna())
            exp.update(u.group[~sd])
    assert runs and nights and exp
    return runs,nights,exp


def select(rows):
    """Reserve ten ordinary fresh QSO origins. Prefer genuinely deep stellar matches."""
    selected = {}
    seen = set()
    for tag,quota in [('hlc',16),('qso',10),('other',10)]:
        def eligible(x):
            if x['name'] in selected:return False
            if tag=='hlc':return 'hlc' in x['roles'] and x['stars']>0
            if 'hlc' in x['roles']:return False
            return tag!='qso' or 'fresh' in x['roles']
        candidates = [r for r in rows if eligible(r)]
        for _ in range(quota):
            if not candidates:break
            def rank(a):
                return (not a['stars'],not a['external_faint'],not a['new_runs'],
                        not bool(set(a['runs'])-seen),-a['external_faint'],-a['ground_faint'],
                        -a['new_nights'],-a['new_exp'],order(a['name']))
            choice = min(candidates,key=rank)
            selected[choice['name']] = choice
            seen.update(choice['runs'])
            candidates.remove(choice)
    return selected


def register():
    plan = B/'v2.4/joint/registration/private_full_coordinate_plan.json'
    entries = read_summary(plan)['cores']
    by = {e['core']:e for e in entries}
    prev = set()
    for root in (*HISTORY,O):
        a = read_summary(root/'private_selection.json')
        prev.update(a['entries'])
        prev.update(a.get('missing',[]))
    prior = set().union(*(read_summary(B/f'v2.{i}/private_visit_design.json')['origins'] for i in (9,10,11,12)))
    hlc = {p.stem for p in (B/'v2.5/private_s82_exit').glob('*.parquet')}
    gps = {e['core'] for e in gps_registration(B,entries)[2]}
    others = sorted(set(by)-prev-prior-hlc-gps,key=order)[:1000]
    names = sorted(((hlc|gps)&set(by)-prev)|set(others),key=order)
    runs,nights,exposures = history()
    tables,counts = census()
    ownerpath = B/'v2.12/production/private_owners.json'
    owners = read_summary(ownerpath)['origins']

    def inspect(n):
        p = B/'v2.6/visits'/(n+'.parquet')
        src = Path(by[n]['source'])
        raw = src/'detections.csv'
        if n not in owners or not (p.is_file() and raw.is_file() and (B/'v2.12/production/delta'/p.name).is_file()):
            return 'missing'
        size = raw.stat().st_size
        if size>MAX_BYTES:return 'size'
        v = pd.read_parquet(p,columns=['reference','is_holdout','survey','group','instrument','observation_time'],
                            use_threads=False)
        t = v[~v.is_holdout]
        late = t[t.survey.eq('NSC')].drop_duplicates('group')
        sd = t[t.survey.eq('SDSS')]
        if not len(late) or not len(sd):return 'one_survey'
        dates = observing_night(late.assign(exposure_id=late.group))
        if dates.isna().any():return 'night'
        ids = set(sd.group.str.rsplit(':',n=1).str[0])
        tag = 'HLC' if n in hlc else 'GPS1+' if n in gps else None
        roles = ['hlc' if n in hlc else 'gps' if n in gps else 'ordinary']
        if n not in prior:roles.append('fresh')
        if tag is None:
            q = tables['HLC'].iloc[:0]
        else:
            a = ownerpath.parent/'owners'/p.name
            assert digest(a)==owners[n][1]
            u = pd.read_parquet(a,columns=['physical_id','reference_used','holdout_reference'],use_threads=False)
            ids0 = u.physical_id[~(u.reference_used|u.holdout_reference)]
            part = tables[tag]
            index = part.index.get_indexer(ids0)
            q = part.iloc[index[index>=0]]
        return dict(name=n,roles=roles,size=size,csv=(src/'validation/gaia.csv').is_file(),
            runs=sorted(ids),new_runs=len(ids-runs),nights=dates.nunique(),new_nights=len(set(dates)-nights),
            nexp=len(late),new_exp=len(set(late.group)-exposures),stars=len(q),
            external_faint=q.r.between(22,23.5,inclusive='left').sum(),
            ground_faint=q.observed_r.between(22,23.5,inclusive='left').sum(),
            migration=matrix(q.observed_r,q.r))
    with ThreadPoolExecutor(10) as pool:
        results = list(pool.map(inspect,names))
    rows = [r for r in results if isinstance(r,dict)]
    chosen = select(rows)
    assert chosen and not set(chosen)&prev
    def metadata(items):
        out = {}
        for tag in ['hlc','gps','ordinary','fresh']:
            g = [r for r in items if tag in r['roles']]
            out[tag] = dict(blocks=len(g),runs=len({x for r in g for x in r['runs']}),
                            unseen_runs=sum(r['new_runs']>0 for r in g),
                            stars=sum((r['migration'] for r in g),start=np.zeros((7,7),int)))
        return out
    info = model.clean(dict(code=CODE,plan=digest(plan),owners=digest(ownerpath),anchor=BASE,inputs=PAIRS,
                bins=LABELS,axes=['observed_r','external_r'],archive=counts,
                prior_blocks=len(prev),tried=len(names),excluded=pd.Series([r for r in results if isinstance(r,str)]).value_counts().to_dict(),
                remaining=dict(hlc=len((hlc&set(by))-prev),gps=len(gps-prev)),
                eligible=metadata(rows),selected=metadata(chosen.values()),blocks=len(chosen),
                bytes=sum(x['size'] for x in chosen.values()),max_per_block=MAX_BYTES))
    save_json(OUT/'private_selection.json',model.clean(dict(entries=chosen,**info)))
    save_json(D/'footprint.json',dict(selection=digest(OUT/'private_selection.json'),**info))
    print('footprint',len(chosen),info['remaining'],info['bytes'],flush=True)


def visit(n):
    """Same J owners and held extraction as v213, omitting the unused L reference graph."""
    p = data.D/(n+'.parquet')
    if p.exists() and p.with_suffix('.json').exists():
        note = read_summary(p.with_suffix('.json'))
        assert note['sha']==digest(p) and note['code']==CODE
        return
    t = data.targets(n)
    src = Path(data.prod.REG[n]['source'])
    cache = B/'v2.6/visits'/p.name
    assert digest(cache)==read_summary(cache.with_suffix('.json'))['sha256']
    h = pd.read_parquet(cache,columns=['reference','detection_id','is_holdout'],use_threads=False)
    h = h[h.is_holdout & (pd.util.hash_pandas_object(h.reference,index=False)%5==0)]
    flag = B/'v2.7/reference-flags'/(n+'.json')
    mark = read_summary(flag)
    if mark['rejected']:
        assert digest(flag.with_suffix('.parquet'))==mark['amendment']
        h = h[~h.detection_id.isin(pd.read_parquet(flag.with_suffix('.parquet')).detection_id)]
    g = h[['reference','detection_id']].assign(sample='held',physical_id='gal:'+h.reference.astype(str))
    x = t.explode('ids').rename(columns={'ids':'detection_id'})
    x['member'] = x.detection_id.isin(t.fit_ids.explode())
    assert x.member.sum()==t.fit_ids.map(len).sum()
    z = pd.concat([x.drop(columns=['fit_ids']),g.assign(member=True)],ignore_index=True)
    assert z.detection_id.is_unique
    v = data.native(src,data.prod.REG[n],set(z.detection_id),indexed=True)
    assert len(v)==len(z)
    v = v.merge(z,on='detection_id',validate='1:1')
    v['origin'] = n
    v.to_parquet(p.with_suffix('.part'),compression='zstd',index=False)
    p.with_suffix('.part').replace(p)
    save_json(p.with_suffix('.json'),dict(sha=digest(p),code=CODE,anchor=BASE))


def archive(n):
    try:
        visit(n)
    except FileNotFoundError:
        print('missing',n,flush=True)
        return n


def intake():
    data.SEL = read_summary(OUT/'private_selection.json')['entries']
    data.D.mkdir(exist_ok=True)
    data.EXTRA_MATCH = additional
    data.LIMITS = {'QSO':999999,'old':0,'HLC':999999,'GPS1+':999999,
                   'Gaia':700,'NSConly':0,'noSDSS':0,'other':0}
    data.prod.setup(B)
    data.LABEL = data.labels()
    with ProcessPoolExecutor(20,mp_context=get_context('fork')) as pool:
        missing = [k for k in pool.map(archive,data.SEL) if k]
    if missing:
        rec = read_summary(OUT/'private_selection.json')
        rec['entries'] = {k:v for k,v in data.SEL.items() if k not in missing}
        rec['missing'] = sorted(set(rec.get('missing',[]))|set(missing))
        save_json(OUT/'private_selection.json',rec)
        data.SEL = rec['entries']
    assert data.SEL
    gids = pd.concat([pd.read_parquet(data.D/(n+'.parquet'),columns=['gid']).gid.dropna()
                      for n in data.SEL],ignore_index=True)
    ids = pd.Index(gids[gids!=''].unique().astype('int64'))
    paths = sorted(Path('/global/cfs/cdirs/cosmo/data/gaia/dr3/fits').glob('GaiaSource_*.fits'))
    ends = [int(p.stem.split('-')[-1]) for p in paths]
    by = np.array([bisect_left(ends,x) for x in ids.to_numpy()>>43])
    with ProcessPoolExecutor(10,mp_context=get_context('fork')) as pool:
        dr = pd.concat(pool.map(data.lookup,[(paths[i],ids[by==i]) for i in np.unique(by)]))
    dr.to_parquet(OUT/'truth.part')
    (OUT/'truth.part').replace(OUT/'private_truth.parquet')
    print('visits',len(data.SEL),'missing',len(missing),'Gaia',len(dr),flush=True)


def run():
    assert os.environ['SLURM_JOB_ID'] and digest(B/'v2.12/release.json')==BASE
    OUT.mkdir(parents=True,exist_ok=True)
    selection = OUT/'private_selection.json'
    if not selection.exists():register()
    assert read_summary(D/'footprint.json')['code']==CODE and read_summary(selection)['code']==CODE
    data.W = phot.W = model.W = OUT
    data.D = phot.D = OUT/'visits'
    phot.CACHE = model.CACHE = OUT/'native'
    model.GPATH = OUT/'private_join.parquet'
    if (D/'intake.json').is_file():
        rec = read_summary(D/'intake.json')
        assert rec['selection']==digest(selection) and rec['sha']==digest(model.GPATH)
        return
    if not (OUT/'private_truth.parquet').exists():
        p = get_context('fork').Process(target=intake)
        p.start()
        p.join()
        if p.exitcode:raise RuntimeError('v218 intake failed')
    phot.run()
    t = model.load()
    assert 'refmag' in t and t.detection_id.is_unique
    stars = {}
    for name in PAIRS:
        a = t[t['sample'].eq(name)].drop_duplicates('sid')
        h = a[a.zone.eq(3)&a['mode'].eq('joint_multi_epoch')]
        stars[name] = dict(n=len(a),all=matrix(a.r,a.refmag),multi=matrix(h.r,h.refmag))
    stats = t.groupby('sample').sid.agg(['size','nunique'])
    save_json(D/'intake.json',model.clean(dict(rows=len(t),samples=stats.to_dict('index'),sha=digest(model.GPATH),
              selection=digest(selection),footprint=digest(D/'footprint.json'),blocks=t.origin.nunique(),
              stars=stars,bins=LABELS,axes=['observed_r','external_r'],code=CODE,base=BASE,
              missing=len(read_summary(selection).get('missing',[])))))
    print('intake',len(t),stats,flush=True)


if __name__=='__main__':run()
