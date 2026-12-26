"""Prospective v2.17 sky selection, signed visits and six-update L control only."""
import os
from pathlib import Path
from multiprocessing import get_context
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from . import stellar_solve_v216 as solve
from .stellar_intake_v215 import B, W, V, O, BASE, key, data, phot, model, additional
from .unified_selection_v27 import observing_night
from .io import read_summary, save_json, digest

D = B / 'v2.17'
OUT = D / 'fresh'
OLD = (W, V, O / 'expanded', B / 'v2.16/new')


def order(n):
    return key('v217:' + n)


def historical():
    runs, exposures, nights = set(), set(), set()
    for root in OLD:
        for batch in pq.ParquetFile(root/'private_join.parquet').iter_batches(
                columns=['group','night'], batch_size=500_000):
            h = batch.to_pandas().drop_duplicates()
            early = h.group.str.startswith('SDSS:')
            runs.update(h.group[early].str.rsplit(':',n=1).str[0])
            exposures.update(h.group[~early])
            nights.update(h.night[~early].dropna())
    assert runs and exposures and nights
    return runs, exposures, nights


def support(t, old):
    """Pre-screen observing opportunities. Only exposure identities enter the ranking."""
    v = t[t.survey.eq('NSC')]
    nref = v.reference.nunique()
    sd = t[t.survey.eq('SDSS')]
    if not len(sd) or nref < 30:
        return
    # Use the same site, TT to UTC and local date as the historical joined visits.
    u = v.drop_duplicates('group').assign(exposure_id=lambda x:x.group)
    date = observing_night(u)
    if date.isna().any():
        return
    runs = set(sd.group.str.rsplit(':',n=1).str[0])
    exp = set(u.group)
    nights = set(date)
    return dict(groups=t.group.nunique(), ref=nref, visits=len(t), nights=len(nights),
                nruns=len(runs), nexp=len(exp),
                support=float((t.groupby('group').reference.nunique()>=12).mean()),
                fresh_run=len(runs-old[0]),fresh_exp=len(exp-old[1]),fresh_night=len(nights-old[2]))


def rank(x):
    run = x['fresh_run']==x['nruns']
    late = x['fresh_exp']==x['nexp'] and x['fresh_night']==x['nights']
    return (not (run and late), x['nights']<2, not run, not late,
            -x['fresh_night']/x['nights'], -x['fresh_exp']/x['nexp'],order(x['name']))


def register():
    plan = B/'v2.4/joint/registration/private_full_coordinate_plan.json'
    by = {r['core']:r for r in read_summary(plan)['cores']}
    prev = set().union(*(read_summary(d/'private_selection.json')['entries'] for d in (*OLD,O)))
    # If an old run had inaccessible registered fields, never promote them as new either.
    for root in (*OLD,O):
        prev.update(read_summary(root/'private_selection.json').get('missing',[]))
    prior = set().union(*(read_summary(B/f'v2.{i}/private_visit_design.json')['origins'] for i in (9,10,11,12)))
    unused = set(by)-prev
    stripe = {p.stem for p in (B/'v2.5/private_s82_exit').glob('*.parquet')}&unused
    ordinary = unused-prior-stripe
    names = sorted(set(sorted(ordinary,key=order)[:1500])|stripe,key=order)
    historical_groups = historical()

    def inspect(n):
        p = B/'v2.6/visits'/(n+'.parquet')
        src = Path(by[n]['source'])
        raw = src/'detections.csv'
        if not (p.is_file() and raw.is_file() and (B/'v2.12/production/delta'/p.name).is_file()):
            return
        size = raw.stat().st_size
        if size>850_000_000:
            return
        v = pd.read_parquet(p,columns=['reference','is_holdout','survey','group','instrument','observation_time'],
                            use_threads=False)
        result = support(v[~v.is_holdout],historical_groups)
        if not result:
            return
        # "fresh" controls whether QSO is retained by the archived intake.
        roles = ([] if n in prior else ['fresh']) + (['hlc'] if n in stripe else ['ordinary'])
        return dict(name=n,roles=roles,size=size,csv=(src/'validation/gaia.csv').is_file(),**result)

    with ThreadPoolExecutor(12) as pool:
        rows = [r for r in pool.map(inspect,names) if r]
    chosen, counts = {}, {}
    for tag,limit in [('hlc',8),('ordinary',36)]:
        group = [r for r in rows if tag in r['roles']]
        counts[tag] = len(group)
        chosen.update({x['name']:x for x in sorted(group,key=rank)[:limit]})
    assert chosen and not set(chosen)&prev and not set(chosen)&prior-stripe
    info = dict(tried=len(names),candidates=counts,blocks=len(chosen),
                by_kind={k:sum(k in r['roles'] for r in chosen.values()) for k in counts},
                historical_groups=list(map(len,historical_groups)),registered_bytes=sum(x['size'] for x in chosen.values()),
                all_new_both=sum(not rank(x)[0] for x in chosen.values()),
                all_new_runs=sum(x['fresh_run']==x['nruns'] for x in chosen.values()),
                all_new_exposures=sum(x['fresh_exp']==x['nexp'] for x in chosen.values()),
                all_new_nights=sum(x['fresh_night']==x['nights'] for x in chosen.values()),
                plan=digest(plan),anchor=BASE,code=digest(Path(__file__)))
    save_json(OUT/'private_selection.json',model.clean(dict(entries=chosen,**info)))
    save_json(D/'fresh_footprint.json',model.clean(dict(selection=digest(OUT/'private_selection.json'),**info)))
    print('registration',info,flush=True)


def intake():
    if not (OUT/'private_selection.json').exists():
        register()
    assert read_summary(D/'fresh_footprint.json')['code']==digest(Path(__file__))
    data.W=phot.W=model.W=OUT
    data.D=phot.D=OUT/'visits'
    phot.CACHE=model.CACHE=OUT/'native'
    model.GPATH=OUT/'private_join.parquet'
    if (D/'intake.json').is_file():
        rec=read_summary(D/'intake.json')
        assert rec['selection']==digest(OUT/'private_selection.json') and rec['sha']==digest(model.GPATH)
        return
    if not (OUT/'private_truth.parquet').exists():
        data.EXTRA_MATCH=additional
        data.LIMITS={'QSO':999999,'old':0,'HLC':2000,'GPS1+':3000,'Gaia':1800,'NSConly':0,'noSDSS':0,'other':0}
        data.run()
    phot.REF_DIVISOR=1
    phot.run()
    t=model.load()
    stats=t.groupby('sample').sid.agg(['size','nunique'])
    save_json(D/'intake.json',model.clean(dict(rows=len(t),samples=stats.to_dict('index'),sha=digest(model.GPATH),
        selection=digest(OUT/'private_selection.json'),blocks=t.origin.nunique(),base=BASE,
        missing=len(read_summary(OUT/'private_selection.json').get('missing',[])))))


def local_network():
    """Use exactly the L column of v2.16 without incurring the cost of A, G and H."""
    solve.D,solve.OUT=D,OUT
    src=OUT/'private_join.parquet'
    sha=digest(src)
    assert sha==read_summary(D/'intake.json')['sha']
    path=D/'private_fresh_net.parquet'
    receipt=D/'fresh_net.json'
    solve.SIGN=[sha,BASE,'L',digest(Path(solve.__file__)),digest(Path(solve.ker.__file__)),digest(Path(__file__))]
    if receipt.exists():
        ticket=read_summary(receipt)
        assert ticket['code']==solve.SIGN and ticket['sha']==digest(path)
        return
    solve.ker.ND=48
    solve.prod.setup(B)
    fields=('sample sid physical_id kind group component prole gi0 sigma_east_mas sigma_north_mas '
            'a0 a1 a2 a3 cx cy dxe dxn jx jy ra_deg dec_deg p22 magnitude_error_median magok '
            'pointlike r obs_gi sec_z ze zn chrom origin observation_time').split()+solve.ker.GP
    f=pd.read_parquet(src,columns=fields,filters=[('sample','=','ref')])
    f=solve.peel(f).reset_index(drop=True)
    f['prole']='galaxy'
    names=pd.Index(sorted(f.group.unique()))
    f['conn']=f.group.map(solve.connected(f,names))
    checks=solve.basis(f)
    solve.F=f
    solve.IX=f.groupby('conn').indices
    labels=sorted(solve.IX,key=lambda x:-len(solve.IX[x]))
    solve.TMP=D/('parts-fresh-L-'+sha[:8])
    solve.TMP.mkdir(exist_ok=True)
    print('network L',len(f),len(labels),flush=True)
    os.environ['DPM_CG_THREADS']='6'
    with ProcessPoolExecutor(8,mp_context=get_context('fork')) as pool:
        rows=list(pool.map(solve.part,[(i,'L') for i in labels]))
    table=pd.concat([pd.read_parquet(solve.TMP/f'{i}-L.parquet') for i in labels])
    assert table.index.is_unique and not len(names.difference(table.index))
    result=dict(components=len(labels),groups=len(table),visits=sum(r['visits'] for r in rows),
                last=np.percentile(table.Llast,[50,95,100]),weak=int((table.Llast>.1).sum()),
                neff=np.percentile(table.Lneff,[5,50,95]),support=table.index.str.startswith('NSC:').sum())
    table.to_parquet(path)
    save_json(receipt,model.clean(dict(sha=digest(path),source=sha,checks=checks,code=solve.SIGN,
                                       summary={'L':result})))
    print('complete',result,flush=True)


def run():
    assert os.environ['SLURM_JOB_ID'] and digest(B/'v2.12/release.json')==BASE
    OUT.mkdir(parents=True,exist_ok=True)
    # Keep the potentially large ingestion heap out of the graph workers.
    p=get_context('fork').Process(target=intake)
    p.start()
    p.join()
    if p.exitcode:
        raise RuntimeError('fresh intake failed')
    local_network()


if __name__=='__main__':
    run()
