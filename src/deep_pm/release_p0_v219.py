"""P0 signed J audit and target opportunity counts. No validation PM readout.

Read signed origin payloads, accepted owner membership and J deltas directly.
Never open the full joined master for a small check. Write only aggregates.
"""
from collections import Counter
from hashlib import sha256
import os
from pathlib import Path

import numpy as np
import pandas as pd

from .io import digest, read_summary, save_json

RELEASE = '83bcffaa47fc3a3d709cdef079d667d6f3b52e6932fe8413bec2f8b23810758b'
BASE = '260481e9ed648ca3636ac8a3a963deef90e4b1c5b438708e05bfa5c8b5152857'
VAR = ['sdss_var', 'nsc_var', 'floor_var', 'shared_reference_var',
       'photometric_var', 'direct_coefficient_var', 'reference_coefficient_cross']
COLUMNS = ['physical_id', 'origin', 'owner', 'status', 'mode', 'r', 'mag_status',
           'ra_deg', 'dec_deg', 'reference_epoch', 'span_years', 'sdss_runs',
           'median_nsc_class_star', 'sdss_native_types', 'has_neighbour_competition',
           'ids', 'fit_ids', 'groups', 'fit_member_sha']
DELTA = ['physical_id', 'scan_zone', 'component', 'reference_used', 'holdout_reference',
         'pointlike', 'ra_deg', 'dec_deg', 'cov4', 'n_core', 'n_k', 'n_l', 'n_m'] + VAR
OUTER = np.sqrt(.4**2 + .210**2 - .075**2)


def verify(path, expected):
    if digest(path) != expected:
        raise ValueError('J dependency did not pass SHA-256')
    return path


def key(ids):
    return sha256('\0'.join(sorted(ids)).encode()).hexdigest()


def audit_cov(f):
    """Flat row-major (east, east rate, north, north rate)."""
    c = np.stack(f.cov4).reshape(-1, 4, 4).astype(float)
    sd = np.sqrt(c[:, [1, 3], [1, 3]])
    scale = np.sqrt(np.diagonal(c, axis1=1, axis2=2))
    if not np.isfinite(c).all() or not (scale > 0).all():
        raise ValueError('nonfinite state or nonpositive variance')
    corr = c / scale[:, :, None] / scale[:, None, :]
    if not np.allclose(corr, corr.transpose(0, 2, 1), atol=1.e-10):
        raise ValueError('asymmetric conditional covariance')
    if np.linalg.eigvalsh(corr).min() < -1.e-10:
        raise ValueError('negative covariance eigenvalue')
    terms = sum(np.stack(f[k]).astype(float) for k in VAR)
    if not np.allclose(terms, sd**2, atol=0, rtol=1.e-5):
        raise ValueError('conditional variance budget did not close')
    return sd, int((c[:, 1, 3] != 0).sum())


def funnel(f, sd):
    """Illustrative science cut, independent of measured motion and colour branch."""
    sel = f.scan_zone.eq(3) & f['mode'].str.startswith('joint')
    out = {'main_joint': int(sel.sum())}
    for name, ok in [
        ('known_r', f.r.notna() & f.r.lt(23.5)),
        ('types6_class08', f.sdss_native_types.map(lambda v: list(v) == [6])
         & f.median_nsc_class_star.ge(.8)),
        ('no_competition', f.has_neighbour_competition.eq(False)),
        ('not_training', f.reference_used.eq(False)),
        ('ten_years', f.span_years.ge(10)),
        ('error10_both', (sd <= 10).all(axis=1)),
    ]:
        sel &= ok
        out[name] = int(sel.sum())
    return out


def cmd(t):
    """Diagnostic CMD only. Select one colour cell per magnitude using disjoint halves."""
    on = t.radius.ge(.075) & t.radius.lt(.21)
    off = t.radius.ge(.4) & t.radius.lt(OUTER)
    even = t.physical_id.str[-1].isin(list('02468ace'))
    usable = t.colour_support.eq(True) & t.obs_gi.ge(-.4) & t.obs_gi.lt(2.4)
    col = np.floor(5*(t.obs_gi+.4))
    counts = []
    for m in [19, 21]:
        bright = t.r.ge(m) & t.r.lt(m+2)
        record = {'r': m}
        for tag, zone in [('on', on), ('off', off)]:
            a = zone & bright
            record[tag] = dict(n=int(a.sum()), main=int((a & t.scan_zone.eq(3)).sum()),
                 early=int((a & t.sdss_runs.gt(0)).sum()),
                 joint=int((a & t['mode'].str.startswith('joint')).sum()),
                 colour=int((a & usable).sum()), test=0)
        record['cells'] = []
        for lo in np.arange(m, m+2, .5):
            here = usable & t.r.ge(lo) & t.r.lt(lo+.5)
            def bins(region):
                return np.bincount(col[here & even & region].astype(int), minlength=14)
            diff = bins(on) - bins(off)
            if diff.max() <= 0:
                continue
            k = int(np.argmax(diff))
            selected = here & ~even & col.eq(k)
            n, b = int((selected & on).sum()), int((selected & off).sum())
            record['cells'].append(dict(r=lo, colour_min=round(.2*k-.4, 2), on=n, off=b))
            record['on']['test'] += n
            record['off']['test'] += b
        a, b = record['on']['test'], record['off']['test']
        record.update(excess=a-b, poisson_proxy=(a-b)/np.sqrt(a+b) if a+b else None,
                      counts_pass=bool(a-b >= 30 and a-b > 4*np.sqrt(a+b)))
        counts.append(record)
    return counts


def field(B, reg, files, name, centre):
    """Nominal origin coverage plus motion amendments. Read no PM or residual columns."""
    a, d = centre
    radius = .62 if name == 'cosmos' else OUTER
    reach = radius + .025
    dx = np.rad2deg(np.arcsin(np.sin(np.deg2rad(reach))/np.cos(np.deg2rad(d))))
    blocks = []
    for n, spec in reg.items():
        l, h = spec['ra']
        s, u = spec['dec']
        if (a-l+dx) % 360 < h-l+2*dx and s-reach < d < u+reach and n+'.parquet' in files:
            blocks.append(n)
    tabs = []
    cols = ['physical_id', 'scan_zone', 'colour_support', 'obs_gi', 'ra_deg', 'dec_deg']
    subset = ['physical_id', 'r', 'sdss_runs', 'mode']
    for n in blocks + ['motion']:
        path = B/'v2.12/production/delta'/(n+'.parquet')
        verify(path, files[path.name])
        g = pd.read_parquet(path, columns=cols, use_threads=False)
        da, dd = np.deg2rad(g.ra_deg-a), np.deg2rad(g.dec_deg-d)
        z = np.sin(dd/2)**2 + np.cos(np.deg2rad(d))*np.cos(np.deg2rad(g.dec_deg))*np.sin(da/2)**2
        g['radius'] = np.rad2deg(2*np.arcsin(np.sqrt(z.clip(0, 1))))
        g = g.loc[g.radius.lt(radius)].copy()
        if not len(g):
            continue
        if n == 'motion':
            import duckdb
            with duckdb.connect(str(B/'v2.9/adopted/v2.8/adoption/amendments.duckdb'), read_only=True) as db:
                db.execute('set threads=2')
                p = db.sql('SELECT physical_id,r,sdss_runs,mode FROM additions').df()
        else:
            origin = B/'v2.7/main-production/origins'/path.name
            p = pd.read_parquet(origin, columns=subset, use_threads=False)
        t = g.merge(p, on='physical_id', how='left', validate='one_to_one')
        if not t['mode'].notna().all():
            raise ValueError('field metadata lost')
        tabs.append(t)
    out = dict(centre=list(centre), radius=radius, candidate_origins=len(blocks),
               origin_pad_deg=.025, counts=[], n=0)
    if not tabs:
        return out
    t = pd.concat(tabs, ignore_index=True)
    if not t.physical_id.is_unique:
        raise ValueError('field identities not unique')
    out.update(n=len(t), main=int(t.scan_zone.eq(3).sum()),
               joint=int((t.scan_zone.eq(3) & t['mode'].str.startswith('joint')).sum()))
    if name != 'cosmos':
        out['counts'] = cmd(t)
    else:
        for lo, hi in [(20,21), (21,22), (22,23), (22,22.5), (22.5,23), (23,23.5)]:
            u = t[t.r.ge(lo) & t.r.lt(hi)]
            out['counts'].append(dict(lo=lo, hi=hi, finite=len(u),
                       main_joint=int((u.scan_zone.eq(3) & u['mode'].str.startswith('joint')).sum())))
    return out


def inspect(B, name, own, files, reg):
    root = B/'v2.12/production'
    path = root/'delta'/(name+'.parquet')
    verify(path, files[path.name])
    meta = read_summary(path.with_suffix('.json'))
    dx = pd.read_parquet(path, columns=DELTA, use_threads=False)
    if not dx.physical_id.is_unique or len(dx) != meta['n']:
        raise ValueError('delta identity or length')
    if name == 'motion':
        import duckdb
        verify(root/'private_motion.parquet', own['motion'])
        src = pd.read_parquet(root/'private_motion.parquet',
               columns=['physical_id', 'fit_ids', 'reference_used', 'holdout_reference'], use_threads=False)
        if not src.physical_id.is_unique or set(src.physical_id) != set(dx.physical_id):
            raise ValueError('motion owner mismatch')
        with duckdb.connect(str(B/'v2.9/adopted/v2.8/adoption/amendments.duckdb'), read_only=True) as db:
            db.execute('SET threads=2')
            cols = ','.join('"'+column+'"' for column in COLUMNS)
            q = db.sql('SELECT '+cols+',key_id FROM additions ORDER BY key_id DESC LIMIT 5000').df()
            if not (q.key_id < 0).all():
                raise ValueError('motion tag')
        owner = src.rename(columns={'fit_ids':'signed_members'})
        q = q.merge(owner, on='physical_id', validate='one_to_one')
        if not all(list(a)==list(b) for a,b in zip(q.fit_ids,q.signed_members)):
            raise ValueError('amendment and signed fit order differ')
        dx = dx[dx.physical_id.isin(q.physical_id)]
        parent_sha = own['motion']
    else:
        p = B/'v2.7/main-production/origins'/path.name
        parent_sha = read_summary(p.with_suffix('.json'))[p.name]
        verify(p, parent_sha)
        owner = pd.read_parquet(verify(root/'owners'/path.name, own['origins'][name][1]), use_threads=False)
        q = pd.read_parquet(p, columns=COLUMNS, use_threads=False)
        q = q.merge(owner, on='physical_id', validate='one_to_one')
        if not (q.origin == name).all() or len(q) != len(owner):
            raise ValueError('origin or owner mismatch')
    if parent_sha != meta['parent'] or not q.physical_id.is_unique or not dx.physical_id.is_unique:
        raise ValueError('duplicate or changed input')
    q["owner"] = q.owner.fillna(q.origin)
    finite = q.status.eq('finite')
    if set(q.physical_id[finite]) != set(dx.physical_id):
        raise ValueError('finite state lost')
    f = q[finite].merge(dx, on='physical_id', validate='one_to_one', suffixes=('_parent',''))
    if not f.reference_epoch.eq(2015.5).all() or not f.component.between(0,3).all():
        raise ValueError('epoch/component')
    if not all(f[k].equals(f[k+'_parent']) or f[k].fillna(False).eq(f[k+'_parent'].fillna(False)).all()
               for k in ['reference_used','holdout_reference']):
        raise ValueError('role changed')
    if not q.r.dropna().lt(23.5).all():
        raise ValueError('r beyond limit')
    if not q.loc[~finite,'mode'].eq('position_only').all():
        raise ValueError('non-finite solution has PM mode')
    sd, cross = audit_cov(f)
    ids = set()
    for row in q.itertuples(index=False):
        if (key(row.ids) != row.physical_id or key(row.fit_ids) != row.fit_member_sha
                or not set(row.fit_ids).issubset(row.ids) or len(row.fit_ids) != len(row.groups)):
            raise ValueError('physical or fit member identity mismatch')
        ids.update(row.fit_ids)
    if len(ids) != q.fit_ids.map(len).sum():
        raise ValueError('reused member')
    def owner_ok(label, group):
        spa = reg.get(label)
        if spa is None:
            return 0
        ll, hh = spa['ra']
        ss, nn = spa['dec']
        return int((((group.ra_deg-ll)%360<hh-ll) & group.dec_deg.ge(ss) & group.dec_deg.lt(nn)).sum())
    def count_inside(g):
        return sum(owner_ok(label, gg) for label, gg in g.groupby('owner'))
    audit = dict(rows=len(q), finite=len(f), status=dict(Counter(q.status)), mode=dict(Counter(q['mode'])),
        missing_r=int(q.r.isna().sum()), mag_status=dict(Counter(q.mag_status)), fit_visits=len(ids),
        pm_cross_nonzero=cross, training=int(f.reference_used.sum()), held_flag=int(f.holdout_reference.sum()),
        response_pointlike=int(f.pointlike.sum()), outside_nominal_parent_owner=len(q)-count_inside(q),
        outside_nominal_J_owner=len(f)-count_inside(f), transferred=int(q.origin.ne(q.owner).sum()),
        both_roles=int((f.reference_used & f.holdout_reference).sum()), flow=funnel(f,sd))
    return audit, set(q.physical_id), ids


def run():
    if not os.environ.get('SLURM_JOB_ID'):
        raise RuntimeError('Slurm only')
    B = Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    w = B/'v2.12'
    release = read_summary(verify(w/'release.json', RELEASE))
    verify(B/'v2.11/release.json', BASE)
    for fn, sha in release['inputs'].items():
        verify(w/fn, sha)
    root = w/'production'
    own = read_summary(root/'private_owners.json')
    files = read_summary(root/'private_state_manifest.json')['files']
    reg = {e['core']:e['spec'] for e in read_summary(B/'v2.4/joint/registration/private_full_coordinate_plan.json')['cores']}
    eligible = sorted((n for n,z in own['origins'].items() if 15000 <= z[0] <= 55000 and
                       z[2] < 1.5e9 and n+'.parquet' in files),
                      key=lambda n: sha256(('219:'+n).encode()).hexdigest())
    out = dict(release=RELEASE, code=digest(Path(__file__)), inputs=release['inputs'],
               opportunities={}, ordinary=[], errors={}, eligible=len(eligible))
    dest = B/'v2.19/p0.json'
    seen, visits = set(), set()
    for i,n in enumerate(['motion']+eligible[:6]):
        try:
            a, ids, fit = inspect(B,n,own,files,reg)
            a['seen_before'] = len(ids & seen)
            a['fit_seen_before'] = len(fit & visits)
            if i: out['ordinary'].append(a)
            else: out['motion'] = a
            seen.update(ids)
            visits.update(fit)
        except Exception as exc:
            import traceback
            traceback.print_exc()
            out['errors']['probe'+str(i)]=type(exc).__name__
        save_json(dest,out)
    fields = {'ngc5272':(205.55,28.38),'ngc5904':(229.64,2.08)}
    for p in (B/'v2.3').glob('*/private_HST_geometric_registration.json'):
        fields.update({r['field']:r['center_deg'] for r in read_summary(p)['selected'] if r['field'] in fields})
    fields['cosmos'] = (150.12,2.20)
    for name,centre in fields.items():
        try:
            out['opportunities'][name] = field(B,reg,files,name,centre)
        except Exception as exc:
            import traceback
            traceback.print_exc()
            out['errors'][name] = type(exc).__name__
        save_json(dest,out)
    return out


if __name__ == '__main__':
    run()
