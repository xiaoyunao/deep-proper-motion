"""P2, NGC 5466: post-freeze, identity-locked J replay and independent controls.

All epochs, memberships and correction trials are private. Only aggregated
masked statistics, hashes and coarsened spatial bins are exported.
"""
import os
import inspect
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd

from . import stellar_cluster_v216 as ngc
from .io import digest, read_summary, save_json
from .stellar_groups_v219 import REFCOV, _cluster_sample
from .unified_model_v212 import clean

SEED = 2245466
PM = ['pm_e', 'pm_n']
A = ['h00', 'h01', 'h10', 'h11']
E = ['re', 'rn']
U = ['G'+str(i) for i in range(10)]
NREP = 1024
XY = ['east', 'north']


def offsets(g, ra='ra_deg', dec='dec_deg'):
    """Azimuthal equidistant offsets in degrees, east positive."""
    u = ngc.unit(g[ra].to_numpy(), g[dec].to_numpy())
    a, d = np.radians(ngc.CENTER)
    ex = [-np.sin(a), np.cos(a), 0]
    ey = [-np.cos(a)*np.sin(d), -np.sin(a)*np.sin(d), np.cos(d)]
    x, y = u@ex, u@ey
    r = np.hypot(x, y)
    f = np.degrees(np.arcsin(r))/np.maximum(r, 1.e-20)
    return g.assign(east=x*f, north=y*f, rad=r*f)


def validate_parent(b, pred, index):
    """Check identities before any PM readout. Keep original order of 48 signed draws."""
    root = b/'v2.23'
    manifest = read_summary(root/'release.json')
    p, d = root/'private_cluster_check.parquet', root/'private_cluster_response.npy'
    for path in (p, d):
        assert digest(path) == manifest['files'][str(path.relative_to(b))]
    syn = np.load(d, allow_pickle=False)
    g = pd.read_parquet(p).reset_index(drop=True)
    assert g.physical_id.is_unique and syn.shape == (1609, 48, 2)
    meta = pd.read_parquet(b/'v2.16/new/private_cluster.parquet')
    assert meta.physical_id.is_unique
    h = meta.set_index('physical_id').loc[g.physical_id].reset_index()
    for k in ('on', 'faint', 'stratum'):
        np.testing.assert_array_equal(g[k], h[k])
    r = h.cmd_R.to_numpy()
    assert (g.on == ((r >= .075) & (r < .210))).all()
    assert ((g.on | h.cmd_R.between(*ngc.BACKGROUND, inclusive='left')) &
            h.cmd_mag.between(18, 23, inclusive='left') & (g.faint == (h.cmd_mag >= 21))).all()
    assert len(g) == len(pred) == len(index)
    assert pred.physical_id.is_unique and index.physical_id.is_unique
    cols = ['cmd_ra', 'cmd_dec', 'cmd_color', 'cmd_mag', 'cmd_R', 'cluster_core']
    g = pd.concat([g, h[cols]], axis=1)
    for t in (index, pred):
        f = t.set_index('physical_id').loc[g.physical_id].reset_index()
        for k in set(PM+['high_quality', 'primary_sample']) & set(f.columns):
            np.testing.assert_array_equal(g[k], f[k])
        g = pd.concat([g, f.loc[:, ~f.columns.isin(g.columns)]], axis=1)
    assert np.isfinite(g[['low_e','low_n','z_e','z_n']].to_numpy(float)).all()
    g = offsets(g, 'cmd_ra', 'cmd_dec')
    for mask, counts in [(g.on,[819,701]), (~g.on,[29,60]), (g.on & g.high_quality,[787,324])]:
        assert g[mask].groupby('faint').size().tolist() == counts
    assert g.on.sum() == 1520 and np.isfinite(g[PM].to_numpy()).all()
    return g, syn


def weights_by(g, cols):
    """Exact common-cell overlap weights, equal distribution for both populations."""
    m = g.groupby(cols+['faint'], observed=True, dropna=False)
    tab = m.size().unstack(fill_value=0)
    if len(tab.columns) != 2:
        return
    support = tab.min(axis=1)
    if support.sum() < 5:
        return
    mi = g.set_index(cols).index
    w = support.reindex(mi).to_numpy()/m.faint.transform('size').to_numpy()
    f = g.faint.to_numpy()
    return g, w*(~f)/support.sum(), w*f/support.sum()


def signed_covariance(w, draws):
    z = np.einsum('n,ndj->dj', w, draws)
    return np.cov(z.T, ddof=1)


def sample_weights(t, b, a):
    """Within photometric stratum and on/off status; preserve signed stratum mass."""
    rng = np.random.default_rng(SEED)
    exp = rng.exponential(size=(NREP,len(t)))
    idx = list(t.groupby(['stratum','on','faint'], observed=True).indices.values())

    def renorm(w):
        z = exp*w
        for i in idx:
            total = w[i].sum()
            if total:
                h = z[:, i]
                z[:, i] = h*(total/h.sum(axis=1))[:,None]
        return z
    return renorm(b), renorm(a)


def ci(x):
    return np.percentile(x, [2.5,97.5], axis=0)


def evaluate(t, b, a, syn):
    mu = t[PM].to_numpy()
    shared = syn[t.index]
    B, F = sample_weights(t, b, a)
    ref = np.random.default_rng(SEED+1).multivariate_normal(np.zeros(2),REFCOV,size=NREP)
    result = {}
    for label, u, w in [('bright',b,B), ('faint',a,F), ('diff',a-b,F-B)]:
        target = ngc.REF if label != 'diff' else np.zeros(2)
        k = u != 0
        v = (u*u)@t[['ind_e','ind_n']].to_numpy()
        cm = signed_covariance(u, shared)
        info = dict(n=k.sum(),on=(k & t.on).sum(),independent_se=np.sqrt(v),
                    synchronized_cov=cm,reference_cov=REFCOV if label != 'diff' else None,
                    supported=t.supported[k].sum(),local=t.local[k].sum(),
                    neff=np.median(t.neff[k].dropna()) if t.neff[k].notna().any() else 0)
        base = u@mu - target
        ss = np.einsum('n,ndj->dj', u, shared)
        noise = (ss-ss.mean(0))[np.arange(NREP)%len(ss)]
        if label != 'diff':
            noise = noise - ref
        base_sample = w@mu - target + noise
        for name, z in [('J',np.zeros_like(mu)),('low',t[['low_e','low_n']].to_numpy()),
                        ('local',t[['z_e','z_n']].to_numpy())]:
            o = base - u@z
            delta = -(w@z)
            after = base_sample + delta
            info[name] = dict(pm=o+target,offset=o,norm=np.linalg.norm(o),
                              norm_ci=ci(np.linalg.norm(after,axis=1)),offset_ci=ci(after),
                              change=-u@z,change_ci=ci(delta),
                              norm_change_ci=ci(np.linalg.norm(after,axis=1)-np.linalg.norm(base_sample,axis=1)))
        if {'zve','zvn'} <= set(t):
            # Bounding sensitivity only. No assumed independence of shared controls.
            zv = t[['zve','zvn']].to_numpy(float)
            if np.isfinite(zv[k]).all():
                dz = abs(u[k])@np.sqrt(np.maximum(zv[k],0))
                j = np.sqrt(v+np.diag(cm))
                info['max_z_se'] = dz
                info['J_minus_Z_se_bounds'] = [np.maximum(0,j-dz),j+dz]
        result[label] = info
    return result


def populations(g, syn):
    data = {}
    for tag,z in [('all',g),('multi',g[g.primary_sample]),('recommended',g[g.high_quality])]:
        row = {'n':len(z),'strata':z.groupby(['on','faint','stratum']).size().to_dict()}
        for method,factor in [('raw',1),('matched',1),('background',.5),('background',1),('background',1.5)]:
            sample = _cluster_sample(z,method,ngc.RATIO*factor)
            if sample is not None:
                row[method+str(factor)] = evaluate(*sample,syn)
        if (~z.on).any():
            sample = _cluster_sample(z.assign(on=~z.on),'raw')
            if sample is not None:
                t,b,a = sample
                row['off'] = evaluate(z.loc[t.index],b,a,syn)
        data[tag] = row
    for tag,method,ref in [('all','matched1',[-2.791,-2.913,1.219]),
                            ('all','background1',[-2.922,-3.120,None]),
                            ('recommended','matched1',[-2.674,-2.727,.814])]:
        pos = data[tag][method]
        for key,i,q in zip(['bright','faint','diff'],[0,0,1],ref):
            if q is not None:
                np.testing.assert_allclose(pos[key]['J']['offset'][i],q,atol=.0012)
    return data


def _fit(t, y, c, center, w=None):
    from .coordinate_metric import fit_vector_motion
    from .standard_motion import icrs_motion
    fit = fit_vector_motion(y,t,c,2015.5,frozen_weight=w)
    pm = icrs_motion(*fit.coeff,center)['pm_icrs_masyr']
    return np.asarray(pm)


def sensitivity(t, y, c, center, fit, pm, j, H, early):
    """Known sky steps and proper motion on actual visits. H is d(PM)/d(plane)."""
    err = []
    for d in (np.array([10.,0.]), np.array([0.,10.])):
        delta = (j@d)*early[:,None]
        direct = _fit(t,y+delta,c,center,fit.weight)-pm
        linear = np.einsum('pni,ni->p',H,delta)
        err.append(np.max(abs(direct-linear)))
    motion = np.array([2.,-1.])
    signal = (j@motion)*(t-2015.5)[:,None]
    fixed = _fit(t,y+signal,c,center,fit.weight)-pm
    robust = _fit(t,y+signal,c,center)-pm
    return [max(err),max(abs(fixed-motion)),max(abs(robust-motion))]


def deletions(t, y, c, center, fit, pm, labels, early):
    for name in np.unique(labels):
        use = labels != name
        rank = use.sum() >= 2 and np.ptp(t[use]) > 0
        joint = early[use].any() and (~early[use]).any()
        result = np.full(4,np.nan)
        if joint and rank:
            d = t[use],y[use],c[use],center
            result = np.r_[_fit(*d,fit.weight[use])-pm,_fit(*d)-pm]
        yield name,joint,rank,*result


def native_residual(y,t,c,j,fit,truth=None):
    """Unknown constant position per stationary control, Gaia truth only for test stars."""
    if truth is None:
        p = np.linalg.inv(c)*fit.weight[:,None,None]
        truth = y[0]+np.linalg.solve(p.sum(0),np.einsum('nij,nj->i',p,y-y[0]))
    return np.linalg.solve(j, (y-truth)[...,None])[...,0]


def replay(g, m, model):
    """One signed reference component. Reuse J sky projection and DR3 propagated factors."""
    from . import stellar_early_v216 as old
    g = g.sort_values(['sid','observation_time']).reset_index(drop=True)
    old.setup_targets(g)
    from .astrometry import project
    base,t,c,j,_,_ = old.apply(g,m,model)
    gi = g.gi0.to_numpy(int)
    y = g[['jx','jy']].to_numpy(float)
    assert np.array_equal(m[1][gi],g.group.to_numpy())
    expected = project(g.ra_deg,g.dec_deg,m[0])-m[2][gi]+(base-g[['cx','cy']].to_numpy())
    np.testing.assert_allclose(expected,y,atol=1.e-4,rtol=0)
    truth = g[['dxe','dxn']].to_numpy(float)
    gp = g[U].to_numpy(float).reshape(-1,2,5)
    labels = g.group.to_numpy(str)
    early = g.kind.eq('APO/r').to_numpy()
    cameras = g.kind.str.split('/').str[0].to_numpy(str)
    raw = g[['cx','cy']].to_numpy()
    shift = np.linalg.solve(j,(y-raw)[...,None])[...,0]
    group_shift = np.linalg.solve(j,(-m[2][gi])[...,None])[...,0]
    rows, remove, steps = [], [], []
    start = np.r_[g.drop_duplicates('sid').index,len(g)]
    ans = np.full((len(g),11),np.nan)
    for i,end in zip(start[:-1],start[1:]):
        s = slice(i,end)
        if end-i<2 or np.ptp(t[s])<=0:
            continue
        role = g.role.iat[i]
        dr = role == 'test'
        target = truth[s] if dr else None
        if dr:
            assert np.isfinite(gp[s]).all() and np.any(gp[s])
        fit,pm,H = old.trial(t[s],y[s],c[s],m[0],target)
        h = np.einsum('pni,nij->npj',H,j[s])
        rv = native_residual(y[s],t[s],c[s],j[s],fit,target)
        if role == 'cluster':
            # Relative to the comparison motion only after the prediction freeze.
            # Do not remove member motions in the Gaia position comparison.
            for lab in (labels[s],cameras[s]):
                for q in deletions(t[s],y[s],c[s],m[0],fit,pm,lab,early[s]):
                    remove.append([g.physical_id.iat[i],*q])
            if len(steps)<128:
                steps.append(sensitivity(t[s],y[s],c[s],m[0],fit,pm,j[s],H,early[s]))
        lever = np.linalg.norm(h,axis=(1,2))
        ans[s] = np.c_[fit.weight,lever/lever.sum(),rv,h.reshape(-1,4),t[s],fit.residual]
        pg = np.einsum('npj,njk->pk',h,gp[s]) if dr else np.zeros((2,5))
        rows.append([g.physical_id.iat[i],*pm,*np.diag(pg@pg.T),np.ptp(t[s])])
    add = pd.DataFrame(ans, columns=['weight','lever',*E,*A,'year','res_x','res_y'])
    add[['shift_e','shift_n']] = shift
    add[['group_e','group_n']] = group_shift
    out = pd.concat([g,add],axis=1)
    out['early'] = early
    out['camera'] = cameras
    frame = pd.DataFrame(rows,columns=['physical_id','de','dn','gv_e','gv_n','span'])
    v = out.dropna(subset=['weight']).merge(frame,on='physical_id',validate='m:1')
    rm = pd.DataFrame(remove,columns=['physical_id','label','joint','rank','fe','fn','re','rn'])
    return v,rm,np.asarray(steps)


def read_controls(b, g, field, lock):
    """Signed source-origin group arrays are in fit_ids order, not representative runs."""
    manifest = read_summary(b/'v2.23/release.json')
    import healpy as hp
    field = field.copy()
    pix = hp.ang2pix(32,field.ra_deg.to_numpy(),field.dec_deg.to_numpy(),lonlat=True)
    field['relevant'] = (pix==3211)|field.rad.le(1.)
    z = pd.concat([g[['physical_id','origin']],
                   field.loc[field.relevant,['physical_id','origin']]],ignore_index=True).drop_duplicates()
    origins = {}
    for origin,s in z.groupby('origin'):
        path = b/'v2.7/main-production/origins'/(str(origin)+'.parquet')
        if not path.is_file():
            continue
        key = str(path.relative_to(b))
        if key not in manifest['files']:
            continue
        assert digest(path) == manifest['files'][key]
        a = pd.read_parquet(path,columns=['physical_id','fit_ids','groups'],
                            filters=[('physical_id','in',s.physical_id.to_list())],use_threads=False)
        assert a.physical_id.is_unique
        for x in a.itertuples():
            assert len(x.fit_ids) == len(x.groups)
            origins[x.physical_id] = dict(zip(x.fit_ids,x.groups))
    h = lock[lock.role.eq('cluster')]
    for pid, f in h.groupby('physical_id'):
        assert dict(zip(f.detection_id,f.group)) == origins[pid]
    early, late = [set(h.loc[h.kind.eq('APO/r').eq(v),'group']) for v in (True,False)]
    field = field.copy()
    field['linkable'] = field.physical_id.isin(origins)
    for name, names in [('same_early',early),('same_late',late)]:
        field[name] = [len(names.intersection(origins.get(i,{}).values())) for i in field.physical_id]
    return field


def robust_stats(t,cols=PM):
    n = len(t)
    if n<5:
        return dict(n=n)
    x = t[cols].to_numpy(float)
    return dict(n=n,mean=x.mean(0),median=np.median(x,axis=0),
                nmad=1.4826*np.median(np.abs(x-np.median(x,axis=0)),axis=0))


def fields(g, field):
    import healpy as hp
    out = {}
    field = field.copy()
    field['pix'] = hp.ang2pix(32,field.ra_deg.to_numpy(),field.dec_deg.to_numpy(),lonlat=True)
    for key in ['spec','confirmed','held']:
        field[key] = field[key].fillna(False).astype(bool)
    field['role'] = np.select([field.spec&field.confirmed,field.spec],['confirmed','other'],'held')
    in_cell = field.pix.eq(3211)
    ex = {'spec':[(246,.115),(165,.558)],'confirmed':[(61,-2.771),(55,-2.345)],
          'held':[(1984,.278),(46,.216)]}
    for role,flag in [('spec',field.spec.fillna(False)),('confirmed',field.role.eq('confirmed')),
                      ('other',field.role.eq('other')),('held',field.held.fillna(False))]:
        split = {}
        for mag in [21,22]:
            sub = flag & field.r.between(mag,mag+1,inclusive='left')
            t = field[sub&in_cell]
            row = {'grid':robust_stats(t), 'disjoint':robust_stats(t[t.role.eq(role)])}
            if role in ex:
                n, median = ex[role][mag-21]
                row['matches_223'] = len(t)==n and abs(t.pm_e.median()-median)<.001
            if len(t):
                row.update(n_origins=t.origin.nunique(), n_overlap=t.linkable.sum(),
                           ranked_cores=t.groupby('origin').size().sort_values(ascending=False).to_numpy(),
                           radial_deg=np.quantile(t.rad,[.16,.5,.84]),in_ngc_origin=t.origin.isin(g.origin).sum(),
                           both_types=(t.spec.fillna(False)&t.held.fillna(False)).sum())
            for name,q in [('grid',t),('deg1',field[sub&field.rad.lt(1)]),
                           ('deg05',field[sub&field.rad.lt(.5)]),('deg021',field[sub&field.rad.lt(.21)])]:
                cm = q.same_early.gt(0)
                cn = q.same_late.gt(0)
                lo,hi = g.obs_gi.dropna().quantile([.1,.9])
                good = q.obs_gi.between(lo,hi)
                row[name+'_conditions'] = {k:robust_stats(s) for k,s in
                    [('all',q),('early',q[cm]),('no_early',q[~cm&q.linkable]),
                     ('late',q[cn]),('both',q[cm&cn]),
                     ('both_colour',q[cm&cn&good]),('no_spectra',q[~q.spec.fillna(False)])]}
            split[str(mag)] = row
        out[role] = split
    return field, out


def boot_gaia(v,groups):
    """Marginal position medians; same bootstrap star and whitened 5-vector for all visits.

    DR3 and bootstrap dispersions are separate sensitivities, never added in quadrature.
    """
    counts = v.groupby('group').sid.nunique()
    names = [q for q in groups if counts.get(q,0)>=5]
    rows = np.zeros((len(groups),2))
    sims = np.zeros((2,NREP,len(groups),2))
    used = v[v.group.isin(names)]
    if not len(used):
        return rows,sims,names
    n = used.sid.nunique()
    rng = np.random.default_rng(SEED+2)
    # Same multiplicity for a DR3 star in every group. Condition on nonempty groups.
    draw = rng.exponential(size=(NREP,n))
    normal = rng.standard_normal((NREP,n,5))
    uid = pd.Index(used.sid.unique())
    for i,name in enumerate(groups):
        if name not in names:
            continue
        z = used[used.group.eq(name)]
        sid = uid.get_indexer(z.sid)
        assert sid.min() >= 0
        y = z[E].to_numpy()
        p = z[U].to_numpy(float).reshape(-1,2,5)
        rows[i] = np.median(y,axis=0)
        sims[1,:,i] = np.median(y[None]-np.einsum('dni,npi->dnp',normal[:,sid],p),axis=1)
        for a in (0,1):
            j = np.argsort(y[:,a])
            w = np.cumsum(draw[:,sid[j]],axis=1)
            sims[0,:,i,a] = y[j[(w>=.5*w[:,[-1]]).argmax(1)],a]
    return rows,sims,names


def project_group(gain,positions,early,target):
    pieces = np.einsum('kij,kj->ki',gain,positions)
    predicted = pieces.sum(0)
    remainder = target-predicted
    result = np.array([pieces[early].sum(0),pieces[~early].sum(0),remainder])
    np.testing.assert_allclose(result.sum(0),target,atol=1e-9)
    return pieces,result


def budget(v,g,groups):
    gaia = v[v.role.eq('test') & v.group.isin(groups)].copy()
    cluster = v[v.role.eq('cluster')]
    early = np.array([q.startswith('SDSS:') for q in groups])
    ngc_h = cluster.groupby(['physical_id','group'])[A].sum().reset_index()
    ngc_h['who'] = g.set_index('physical_id').index.get_indexer(ngc_h.physical_id)
    ngc_h['which'] = pd.Index(groups).get_indexer(ngc_h.group)
    assert ngc_h.who.min()>=0
    x = np.zeros((len(g),len(groups),2,2))
    x[ngc_h.who,ngc_h.which] = ngc_h[A].to_numpy().reshape(-1,2,2)
    t,b,a = _cluster_sample(g,'matched')
    result = {}
    for name,q in [('all',gaia),('inner',gaia[gaia.rad.lt(.5)]),
                   ('outer',gaia[gaia.rad.ge(.5)]),('r18',gaia[gaia.r.ge(18)])]:
        pos,sims,used = boot_gaia(q,groups)
        keep = np.array([z in used for z in groups])
        gi = q.drop_duplicates('sid')
        stats = dict(n=gi.sid.nunique(),used=keep,projected=robust_stats(gi,['de','dn']))
        if len(gi):
            stats.update(med_r=gi.r.median(),med_dr3_se=np.sqrt(gi[['gv_e','gv_n']].median().to_numpy()))
        for band,u in [('bright',b),('faint',a),('diff',a-b)]:
            target = u@t[PM].to_numpy() - (ngc.REF if band!='diff' else 0)
            gain = np.einsum('n,nkij->kij',u,x[t.index])
            by_group,pieces = project_group(gain,pos,early,target)
            H = np.linalg.norm(gain,axis=(1,2))
            sample = np.einsum('kij,rdkj->rdi',gain,sims)
            stats[band] = dict(target=target,step_10mas_early=gain[early].sum(0)*10,
                              common_10mas=gain.sum(0)*10,
                              coverage=H[keep].sum()/H.sum() if H.sum() else None,
                              group_response=gain,group_prediction=by_group,
                              early_late_left=pieces,source_ci=ci(sample[0]),gaia_ci=ci(sample[1]),
                              source_cov=np.cov(sample[0].T),gaia_cov=np.cov(sample[1].T))
            # Unknown DR2/DR3 cross-correlation. Report a bound, exclusive of J's own E0.
            grad = np.einsum('kij,rdkj->rdi',gain[~early],sims[:,:,~early])
            da,db = np.std(grad,axis=1,ddof=1)
            stats[band]['late_rho_sensitivity_se'] = [np.sqrt(np.maximum(0.,da**2+db**2-2*rho*da*db)) for rho in (-1,0,1)]
        result[name] = stats
    return result


def group_stats(g, v, rm, groups):
    t,b,a = _cluster_sample(g, 'matched')
    report = {}
    cameras = sorted(v[v.role.eq('cluster')].camera.unique())
    for i,q in enumerate(groups+cameras):
        cam = q in cameras
        s = v[v.camera.eq(q) if cam else v.group.eq(q)]
        early = s.early.all()
        mask = s.role.eq('cluster')
        a0 = s[mask]
        if not len(a0):
            continue
        label = (str(q) if cam else ('S' if early else 'N')+str(i+1))
        row = dict(kind=sorted(a0.kind.unique()),nights=a0.night.nunique(),
                   years=[a0.year.min(),a0.year.max()],member_visits=len(a0),
                   n=a0.physical_id.nunique(),weight=a0.weight.median(),lever=a0.lever.median(),
                   native_group=a0[['group_e','group_n']].median().to_numpy())
        for role in ['test','held','QSO']:
            r = s[s.role.eq(role)]
            row[role] = dict(n=r.sid.nunique(),pos=robust_stats(r,E),
                             pm=robust_stats(r.drop_duplicates('sid'),['de','dn']))
        comp = a0.join(g.set_index('physical_id')[['faint','on']],on='physical_id')
        for key,u in [('bright',b),('faint',a)]:
            idx = t.index[u>0]
            ids = g.physical_id.loc[idx]
            hit = rm[rm.label.eq(q)&rm.physical_id.isin(ids)]
            z = hit[hit.joint&hit['rank']].set_index('physical_id')
            here = comp[comp.physical_id.isin(ids)]
            row[key] = dict(hit=len(hit),lost=int((~hit.joint).sum()),rank_lost=int((~hit['rank']).sum()),
                            survivors=len(z),on=len(ids),
                            med_err=here[['sigma_east_mas','sigma_north_mas']].median().to_numpy(),
                            lever=here.lever.median())
            if len(z)>=5:
                w = pd.Series(u,index=t.physical_id).reindex(z.index).to_numpy()
                row[key].update(fixed_refit=w@z[['fe','fn','re','rn']].to_numpy()/w.sum(),
                                influence_all=w@z[['fe','fn','re','rn']].to_numpy())
        report[label] = row
    return report


def support_stats(g,syn,vis):
    c = vis[vis.role.eq('cluster')]
    lev = c[c.early].groupby('physical_id').lever.sum()
    q = g[g.on].copy()
    q['earlybin'] = np.floor(q.physical_id.map(lev)*10)
    q['colourbin'] = np.floor(q.cmd_color/.10)
    q['scan'] = q.physical_id.map(c[c.early].sort_values('lever').drop_duplicates('physical_id',keep='last').set_index('physical_id').group)
    detail = {}
    axes = ['stratum','competition','scan','earlybin','colourbin']
    for s in (2,4,5):
        w = weights_by(q,axes[:s])
        if w is None:
            detail['+'.join(axes[:s])] = {'insufficient':True}
            continue
        d = evaluate(*w,syn)
        d['effective_n'] = [1/(v@v) for v in w[1:]]
        detail['+'.join(axes[:s])] = d
    # Position and membership sensitivities only; never used to correct a measurement.
    for name,h in q.groupby('faint'):
        xy = h[XY].to_numpy()
        y = h[PM].to_numpy()
        beta = np.linalg.lstsq(xy-xy.mean(0),y-y.mean(0),rcond=None)[0]
        detail[str(name)] = dict(n=len(h),near=h.competition.sum(),gi=h.obs_gi.median(),
            pair_gradient_per_deg=beta,edge_shift_at_021=np.linalg.norm(beta,axis=0)*.21,
            scatter=robust_stats(h)['nmad'],dispersion_se_per_1mas=1/np.sqrt(len(h)))
    return detail


def photometry(g,b):
    data = pd.read_parquet(b/'v2.16/new/private_cluster.parquet')
    output = dict(area=ngc.AREA,nominal_area=np.pi*np.diff(np.square(ngc.TARGET))[0],
                  command_digest=ngc.CMD_SHA,matched=len(data))
    try:
        parent,path = ngc._phot(b)
    except (StopIteration,FileNotFoundError):
        parent = None
        output['parent_status'] = 'not archived locally; see v20_ngc_photometry_summary'
    if parent is not None:
        assert digest(path.parent/'sample_registration.json')==ngc.CMD_SHA
        output['optical_digest'] = digest(path)
    for key,reg in [('target',ngc.TARGET),('off',ngc.BACKGROUND)]:
        output[key] = []
        for lo in np.arange(18.,23.,.5):
            m = data.on.eq(key=='target') & data.cmd_mag.between(lo,lo+.5,inclusive='left')
            v = g[g.on.eq(key=='target') & g.cmd_mag.between(lo,lo+.5,inclusive='left')]
            row = dict(start=lo,matched=m.sum(),joint=len(v),recommended=v.high_quality.sum(),
                       competition=v.competition.sum())
            if parent is not None:
                p = parent[parent.radius.between(*reg,inclusive='left') &
                           parent.r0.between(lo,lo+.5,inclusive='left')]
                row.update(parent=len(p),cmd=p.cmd_v20.sum())
            output[key].append(row)
    return output


def spatial(g,v,field,groups):
    """Coarse support overlays at the registered two scales; no source coordinates."""
    import healpy as hp
    xy = hp.boundaries(32,3211,step=48).T
    ra,dec = hp.vec2ang(xy,lonlat=True)
    pix = offsets(pd.DataFrame(dict(ra_deg=ra,dec_deg=dec)))[XY].to_numpy()
    out = dict(cell_edge=pix)
    det = v[v.group.isin(groups)]
    Gaia = v[v.role.eq('test')].drop_duplicates('sid')
    stars = g.assign(de=g.pm_e-ngc.REF[0],dn=g.pm_n-ngc.REF[1])
    pts = {'CMD':stars, 'Gaia':Gaia}
    for name in ['confirmed','other','held']:
        z = field[field.role.eq(name)]
        pts[name] = z.assign(de=z.pm_e,dn=z.pm_n)
    for name,size,step in [('zoom',.55,.125),('wide',2.,.5)]:
        view = dict(size=size,step=step,points={},support=[])
        for key,q in pts.items():
            q = q[q[XY].abs().max(axis=1).lt(size)]
            h = q.assign(u=np.floor(q.east/step),w=np.floor(q.north/step))
            s = h.groupby(['u','w'])
            z = s.size()
            z = z[z>=10]
            table = np.column_stack([(z.index.to_frame(index=False).to_numpy()+.5)*step,
                                    z.to_numpy(),s[['de','dn']].median().reindex(z.index).to_numpy()])
            view['points'][key] = dict(table=table,n=len(q),shown=z.sum())
        # Occupied coarse cells only. Empty boxes are not assertions of missing chips.
        for gid in groups:
            z = det[det.group.eq(gid)]
            p = step/2
            keep = z[z[XY].abs().max(axis=1).lt(size)]
            cells = keep.groupby([np.floor(keep.east/p),np.floor(keep.north/p)]).sid.nunique()
            v1 = cells[cells>=5].index.to_frame(index=False).to_numpy()
            view['support'].append(dict(early=z.early.all(),centres=(v1+.5)*p,
                                        n=z.sid.nunique(),leverage=z.lever.mean()))
        out[name] = view
    return out


def _process(f):
    # Models and frozen component solutions are shared read-only via fork.
    return replay(f, COMPONENTS[int(f.component.iat[0])], MODEL)


def run_replay(b,lock,threads):
    from multiprocessing import get_context
    from concurrent.futures import ProcessPoolExecutor
    from .physics_v224 import reference
    global COMPONENTS, MODEL
    COMPONENTS = {int(k):reference(b,int(k)) for k in lock.component.unique()}
    MODEL = read_summary(b/'v2.12/lock.json')['model']
    ns = min(max(threads,1),8)
    parts = [f.copy() for _,f in lock.groupby(['component',lock.sid%ns])]
    if ns>1:
        with ProcessPoolExecutor(ns,mp_context=get_context('fork')) as pool:
            outputs = list(pool.map(_process,parts))
    else:
        outputs = [_process(z) for z in parts]
    v,r,steps = zip(*outputs)
    v = offsets(pd.concat(v,ignore_index=True))
    return v,pd.concat(r,ignore_index=True),np.concatenate([x for x in steps if len(x)])


def nearby(d):
    import duckdb
    with duckdb.connect() as db:
        db.execute("set threads=4; set memory_limit='6GB'; set preserve_insertion_order=false")
        db.read_parquet(str(d/'private_index.parquet')).create_view('idx')
        db.read_parquet(str(d.parent/'v2.23/private_cluster_check.parquet')).create_view('cluster')
        fields = """physical_id,origin,mode,scan_zone,r,obs_gi,high_quality,primary_sample,
                  competition,ra_deg,dec_deg,pm_e,pm_n,spec,held,confirmed"""
        here = db.sql(f"select {fields} from idx semi join cluster using(physical_id)").df()
        field = db.sql(f"""select {fields} from idx where ra_deg between 208 and 215
                       and dec_deg between 25 and 32 and mode='joint_multi_epoch' and scan_zone=3
                       and r>=21 and r<23 and (spec or held)""").df()
    assert field.physical_id.is_unique
    return here,offsets(field)


def locked(b,d,seed):
    """Freeze/reuse expensive J replay separately from the P1 prediction receipt."""
    from .physics_v224 import panel, write_private
    p = d/'private_cluster_visits.parquet'
    q = d/'private_cluster_remove.parquet'
    receipt = d/'private_cluster_audit.json'
    if receipt.exists():
        a = read_summary(receipt)
        if a['input']==seed and digest(p)==a['visits'] and digest(q)==a['remove']:
            return pd.read_parquet(p),pd.read_parquet(q),a
        raise ValueError('P2 replay changed, keep old outputs and use new version')
    source = panel(b,filters=[('split','=','eval'),('role','in',['cluster','test','QSO','held'])])
    origin = source.loc[source.role.eq('cluster'),'origin'].unique()
    keep = source[source.origin.isin(origin)].copy()
    assert keep.member.all() and keep.sid.groupby(keep.physical_id).nunique().max()==1
    assert keep[keep.role.eq('cluster')].physical_id.nunique()==1609
    v,rm,steps = run_replay(b,keep,int(os.getenv('NCPU','8')))
    print('P2 replay',len(v),len(rm),steps.max(0),flush=True)
    write_private(v,p)
    write_private(rm,q)
    a = dict(input=seed,visits=digest(p),remove=digest(q),n_injection=len(steps),
             step_fixed_robust_max=steps.max(0),source_blocks=len(origin),visits_n=len(v),
             counts=v.groupby('role').sid.nunique().to_dict())
    save_json(receipt,clean(a))
    return v,rm,a


def control_projection(v):
    """Same-observation PM identity from stationary controls or the DR3 prior."""
    scores = {}
    for name in ['test','held','QSO']:
        z = v[v.role.eq(name)].copy()
        if len(z)<5:
            scores[name] = dict(n=len(z))
            continue
        hits = np.einsum('nij,nj->ni',z[A].to_numpy().reshape(-1,2,2),z[E].to_numpy())
        z[['e','n']] = hits
        u = z.groupby('sid')
        parts = z.groupby(['sid','early'])[['e','n']].sum().unstack(fill_value=0)
        pair = u.early.nunique()==2
        u = u.first()[pair]
        if len(u)<5:
            scores[name] = dict(n=len(u))
            continue
        early = parts.xs(True,level=1,axis=1).reindex(u.index).to_numpy()
        late = parts.xs(False,level=1,axis=1).reindex(u.index).to_numpy()
        rem = u[['de','dn']].to_numpy()-early-late
        scores[name] = dict(n=len(u),pm=robust_stats(u,['de','dn']),early=early.mean(0),
                            late=late.mean(0),remaining=rem.mean(0),max_masyr=np.max(abs(rem)))
    return scores


def donor_summary(g,edges,ctrl,fit,syn,donor_draws):
    """Collapse signed member weights onto each distinct donor *before* variance.

    Differentiate through the 15 mas/yr radial clip and shared regression.
    Unmatched common draws are bounded from the E0 common marginal.
    """
    assert ctrl.physical_id.is_unique and not ctrl.physical_id.isin(g.physical_id).any()
    assert set(g.physical_id[g.local])==set(edges.target)
    assert not edges.duplicated(['target','control']).any()
    src = pd.Index(g.physical_id)
    donors = pd.Index(ctrl.physical_id)
    i = src.get_indexer(edges.target)
    k = donors.get_indexer(edges.control)
    assert i.min()>=0 and k.min()>=0 and ctrl.role.eq('control').all()
    x = np.column_stack([np.ones(len(ctrl)),ctrl.r-21])
    y = ctrl[PM].to_numpy()-x@np.asarray(fit['coef'])
    l = np.linalg.norm(y,axis=1)
    p = y / np.maximum(l[:,None],1.e-12)
    jac = np.tile(np.eye(2),(len(ctrl),1,1))
    out = l>15
    jac[out] -= p[out,:,None]*p[out,None,:]
    jac *= np.minimum(1,15/np.maximum(l,1.e-12))[:,None,None]
    v = np.zeros((len(ctrl),2,2))
    v[:,0,0] = ctrl.ve
    v[:,1,1] = ctrl.vn
    v[:,0,1] = v[:,1,0] = ctrl.cen
    graph_weight = edges[['we','wn']].to_numpy()
    pred = g[['low_e','low_n']].to_numpy().copy()
    np.add.at(pred,i,graph_weight*y[k]/np.maximum(1,l[k,None]/15))
    error = np.max(abs(pred-g[['z_e','z_n']].to_numpy()))
    assert error<1.e-7,error
    X = np.kron(np.column_stack([np.ones(len(g)),g.r.fillna(21)-21]),np.eye(2)).reshape(-1,2,4)
    X *= g.supported.to_numpy()[:,None,None]
    hx = np.kron(x,np.eye(2)).reshape(-1,2,4)
    matched = donors.isin(donor_draws)
    synctrl = np.array([donor_draws.get(n,np.zeros((48,2))) for n in donors])
    extra = np.einsum('ndi,ndj->nij',synctrl,synctrl)/47.
    def report(t,u):
        w = np.zeros(len(g))
        w[t.index] = u
        d = np.zeros((len(ctrl),2))
        np.add.at(d,k,w[i,None]*graph_weight)
        h = d[:,:,None]*jac
        x0 = np.einsum('n,npk->pk',w,X)-np.einsum('npi,nik->pk',h,hx)
        par = x0@np.asarray(fit['cov'])@x0.T
        donor = np.einsum('npi,nij,nqj->pq',h,v-extra,h)
        z = np.einsum('npi,ndi->dp',h,synctrl)
        j = np.einsum('n,ndp->dp',w,syn)
        cov = np.cov(j.T,z.T)
        # Worst-case bound on the untracked systematic amplitude, per axis.
        common = np.maximum(0.,ctrl[['ve','vn']].to_numpy()-ctrl[['ind_e','ind_n']].to_numpy())
        bound = np.einsum('npi,ni->p',abs(h[~matched]),np.sqrt(common[~matched]))
        return dict(n_donors=(np.abs(d).sum(1)>0).sum(),fit_cov=par,
                    donor_cov_ex_draws=donor,tracked_z_cov=cov[2:,2:],
                    tracked_cross_JZ=cov[:2,2:],tracked_combined_cov=np.cov((j-z).T),
                    untracked_common_upper=bound,max_abs_weight=np.max(np.abs(d),axis=0))
    res=dict(n=len(ctrl),runs=ctrl.run.nunique(),nights=ctrl.night.nunique(),links=len(edges),
             clipped=out.sum(),closure=error,tracked=matched.sum(),sep_deg=np.quantile(edges.sep,[.16,.5,.84]),
             source_uses=np.quantile(edges.groupby('control').size(),[.16,.5,.84,1.]))
    for name,method in [('matched','matched'),('background','background')]:
        t,b,a = _cluster_sample(g,method)
        res[name] = {l:report(t,u) for l,u in [('bright',b),('faint',a),('diff',a-b)]}
    return res


def donor_audit(g,syn,d,receipt,v):
    import duckdb
    assert g.fold.nunique()==1
    fold = int(g.fold.iloc[0])
    fit = receipt['fit'][fold]
    path = d/f'private_edges_cluster_{fold}.parquet'
    assert digest(path)==fit['graph_cluster'][1]
    edges = pd.read_parquet(path)
    assert len(edges)==fit['graph_cluster'][0]
    if not len(edges):
        assert not g.local.any()
        return dict(n=0,links=0,tracked=0)
    with duckdb.connect() as db:
        db.execute("set memory_limit='4GB'; set threads=4")
        db.register('e',edges)
        db.read_parquet(str(d/'private_index.parquet')).create_view('ind')
        db.read_parquet(str(d/'private_roles.parquet')).create_view('r0')
        cols = 'i.physical_id,i.run,i.night,i.pm_e,i.pm_n,i.ve,i.vn,i.cen,i.ind_e,i.ind_n,i.r'
        ctrl = db.sql(f'''select {cols},r0.role from ind i join r0 using(physical_id)
                      semi join e on e.control=i.physical_id order by i.physical_id''').df()
    draws = {}
    # Recover common signed variation at locked same-object QSO identities only.
    selected = v[v.role.eq('QSO')&v.physical_id.isin(ctrl.physical_id)]
    if len(selected):
        from .physics_v224 import reference
        from .stellar_early_v216 import setup_targets,apply,trial
        model = read_summary(d.parent/'v2.12/lock.json')['model']
        for idx,z in selected.groupby('component'):
            m = reference(d.parent,int(idx))
            for key,q in z.groupby('physical_id'):
                q = q.copy()
                setup_targets(q)
                _,t,c,_,draws0,_ = apply(q,m,model)
                _,pm,H = trial(t,q[['jx','jy']].to_numpy(),c,m[0])
                np.testing.assert_allclose(pm,ctrl.set_index('physical_id').loc[key,PM].to_numpy(float),atol=1e-5,rtol=0)
                noise = draws0 + m[3][q.gi0.to_numpy(int)]
                s = -np.einsum('pni,ndi->dp',H,noise)
                draws[key] = s-s.mean(0)
    return donor_summary(g,edges,ctrl,fit,syn,draws)



def run(b,d):
    from .physics_v224 import RELEASE
    from . import physics_v224 as physics
    assert __debug__ and os.getenv('SLURM_JOB_ID')
    assert digest(b/'v2.12/release.json')==RELEASE
    old = b/'v2.16/new/private_cluster.parquet'
    # Frozen v216_footprint.json; independent of historical code retention.
    assert digest(old)=='a9086a582da011b3f40a8c0927d5e173ce65f27f3d26a0bf14ef4fbe6cfda8c2'
    code = (offsets,_fit,sensitivity,deletions,native_residual,replay,_process,run_replay,locked,
            physics.reference,physics.panel)
    sign = sha256(''.join(map(inspect.getsource,code)).encode()).hexdigest()
    lock = b/'v2.20/private_lock.parquet'
    seed = dict(J=RELEASE,lock=digest(lock),meta=digest(old),receipt=digest(b/'v2.23/release.json'),
                model=digest(b/'v2.12/lock.json'),reference=digest(b/'v2.12/production/reference.json'),
                replay_sha=sign)
    assert seed['lock']==read_summary(lock.with_name('lock.json'))['source']
    p = d/'private_cluster_predictions.parquet'
    assert p.is_file(), 'P1 withheld predictions required before P2'
    receipt = read_summary(d/'public/predict.json')
    assert digest(p) == receipt['products']['cluster']['sha']
    assert digest(d/'public/roles.json') == receipt['inputs']['roles']
    for name,expected in zip(('index','roles'),read_summary(d/'public/roles.json')['hashes']):
        assert read_summary(d/f'private_{name}.json')['sha'] == expected
    pred = pd.read_parquet(p)
    ix, field = nearby(d)
    g,syn = validate_parent(b,pred,ix)
    print('P2 members',len(g),len(field),flush=True)
    sets = populations(g,syn)
    v,rm,replay_receipt = locked(b,d,seed)
    cluster = v[v.role.eq('cluster')]
    ids = cluster.drop_duplicates('physical_id').set_index('physical_id')
    np.testing.assert_allclose(ids.loc[g.physical_id,['de','dn']].to_numpy(),g[PM].to_numpy(),atol=1e-5,rtol=0)
    early = sorted(cluster[cluster.early].group.unique())
    late = sorted(cluster[~cluster.early].group.unique())
    groups = early + late
    print('P2 physical groups',len(early),len(late),flush=True)
    field = field[field.rad.le(3.)]
    field = read_controls(b,g,field,v)
    field,scope = fields(g,field)
    print('P2 controls',field.linkable.sum(),flush=True)
    result = dict(seed=SEED,intervals=NREP,freeze=digest(p),replay=replay_receipt,source=digest(Path(__file__)),
                  members=photometry(g,b),sets=sets,conditions=support_stats(g,syn,v),
                  group_counts=[len(early),len(late)],groups=group_stats(g,v,rm,groups),
                  prediction=budget(v,g,groups),control_pm=control_projection(v),
                  donors=donor_audit(g,syn,d,receipt,v),
                  fields=scope,spatial=spatial(g,v,field,groups))
    out = d/'public/cluster.json'
    result = clean(result)
    if out.exists():
        assert read_summary(out)==result
    else:
        save_json(out,result)
    print('P2 done',digest(out),flush=True)


if __name__=='__main__':
    os.umask(0o077)
    B = Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    run(B,B/'v2.24')

