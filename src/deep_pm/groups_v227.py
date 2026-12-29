"""Reproduce cluster and Gaia panels, then read real stars from the new release."""
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from .catalogue_v226 import Research,sha
from .catalogue_v227 import Catalogue,candidates,group,_basis
from .metrics_v226 import stat

V226 = 'cca228c0408d53e097485d593c2ee6d818885c34006c223dc2dd29083f0a0c24'
V223 = 'fdb7c28ddf349289f12520011c61a8a4456e4ee272a9f53412003f357d3e278b'


def _checked(path,digest):
    if sha(path) != digest:
        raise ValueError('prior version changed '+path.name)
    return path


def _cluster(a,mask,expected):
    """The v2.23 on/side masks already encode CMD cuts and dereddened magnitude."""
    t = a.join(mask.set_index('physical_id')[['on','faint','stratum']],on='physical_id',validate='1:1')
    counts = t.groupby(['on','faint']).size().tolist()
    assert counts == [29,60,819,701] and len(t)==1609
    b = ~t.faint.to_numpy(dtype=bool)
    on = t.on.to_numpy(dtype=bool)
    w = np.zeros((2,len(t)))
    for g in range(8):
        h = on & (t.stratum.to_numpy()==g)
        nb,nf = sum(h&b),sum(h&~b)
        if min(nb,nf):
            w[0,h&b] = min(nb,nf)/nb
            w[1,h&~b] = min(nb,nf)/nf
    ratio = .11789105027447147/.11441458639074605
    side = np.where(on,1.,-ratio)
    ref = np.array([-5.336,-.809])
    result = dict(on=[819,701],side_counts=[29,60],ratio=ratio,reference=ref)
    for tag,W in [('matched1',w),('background1',np.array([b*side,~b*side])),
                  ('side',np.array([b&~on,~b&~on],float))]:
        W /= W.sum(1)[:,None]
        ops = [group(t,x) for x in [*W,W[1]-W[0]]]
        item = {key:np.stack([v[key] for v in ops])
                for key in ['motion','naive_se','se','independent','shared','full']}
        item['bias'] = item['motion'][:2]-ref
        np.testing.assert_allclose(item['motion'],expected[tag]['motion'],atol=1.e-7,rtol=0)
        np.testing.assert_allclose(item['full'],expected[tag]['conditional']['full'],atol=1.e-6,rtol=0)
        result[tag] = item
    result['pass_E'] = abs(result['matched1']['bias'][:,0]) < 1.
    result['pass_N'] = bool(abs(result['matched1']['motion'][2,1]) < .5)
    return result


def _gaia(old,ground,base):
    """Project stored parallax-inclusive positions and 2x5 whitened designs at each TT MJD."""
    from .astrometry import years
    from .coordinate_metric import fit_vector_motion,forward_jacobian,native_covariance
    from .standard_motion import icrs_motion
    from .stereographic import from_record
    binding = base/'v2.7/main-production/adopted_reference.json'
    ref = json.loads((base/'v2.12/production/reference.json').read_text())
    info = json.loads(_checked(binding,ref['parent']).read_text())
    files = old.meta['files']['history']
    gc = ['G'+str(i) for i in range(10)]
    hcols = ['h'+str(i) for i in range(8)]
    use = ['physical_id','detection_id','component','dxe','dxn','observation_time',
           'ra_deg','dec_deg','sigma_east_mas','sigma_north_mas']
    v = pd.read_parquet(old.bound(files['panel']),columns=use+gc)
    v = v[v.physical_id.isin(ground.physical_id)]
    h = pd.read_parquet(old.bound(files['influence']),columns=['detection_id','weight',*hcols])
    v = v.merge(h,on='detection_id',how='left',sort=False,validate='1:1')
    assert len(v)==ground.nfit.sum() and v.weight.notna().all()
    prior = {}
    for k,u in v.groupby('component'):
        d = info['components'][int(k)]
        root = base/d['folder']
        _checked(root/'v22_reference_component_summary.json',d['solution'])
        with np.load(root/'private_c0_unfiltered.npz',allow_pickle=False) as graph:
            center = from_record(graph)
        t = years(u.observation_time)
        j = forward_jacobian(u.ra_deg,u.dec_deg,center)
        c = native_covariance(u[['sigma_east_mas','sigma_north_mas']],50.)
        c = j@c@j.transpose(0,2,1)
        p = j@u[gc].to_numpy().reshape(-1,2,5)
        truth = u[['dxe','dxn']].to_numpy()
        w = u.weight.to_numpy()
        op = u[hcols].to_numpy().reshape(-1,4,2)[:,1::2,:]
        for pid,i in u.groupby('physical_id').indices.items():
            model = fit_vector_motion(truth[i],t[i],c[i],2015.5,frozen_weight=w[i])
            field = icrs_motion(*model.coeff,center)['pm_icrs_masyr']
            gp = np.einsum('npa,naj->pj',op[i],p[i])
            prior[pid] = (field,gp@gp.T)
    x = ground[['E','N']].to_numpy()-np.stack([prior[pid][0] for pid in ground.physical_id])
    ext = np.stack([prior[pid][1] for pid in ground.physical_id])
    pm_err = abs(x-ground[['xe','xn']].to_numpy()).max()
    var_err = abs(ext-np.stack(ground.external).reshape(-1,2,2)).max()
    assert pm_err<1.e-5 and var_err<1.e-5
    return dict(visits=len(v),max_pm_difference=pm_err,max_external_cov_difference=var_err)


def history(base):
    old = Research(_checked(base/'v2.26/solution.json',V226))
    rec = json.loads(_checked(base/'v2.23/release.json',V223).read_text())
    for name in ['v2.23/private_cluster_check.parquet','v2.12/production/reference.json']:
        _checked(base/name,rec['files'][name])
    mask = pd.read_parquet(base/'v2.23/private_cluster_check.parquet')
    decision = json.loads(old.bound('public/decision.json').read_text())
    def past(tag):
        p = base/'v2.26/public'/(tag+'.json')
        return json.loads(_checked(p,decision['inputs'][tag]).read_text())
    expected = past('stars')
    g = pd.read_parquet(old.bound(old.meta['files']['history']['ground']))
    g = g.join(old.index.set_index('physical_id').component,on='physical_id',validate='1:1')
    cl = _cluster(g[g.use.eq('cluster')],mask,past('cluster'))
    out = {'cluster':cl}
    for name in ['Gaia','HLC','GPS1+']:
        a = g[g.use.eq('gaia' if name=='Gaia' else name)].copy()
        v = np.stack(a['cov']).reshape(-1,4,4)[:,1::2,1::2]+np.stack(a.external).reshape(-1,2,2)
        xy = a[['xe','xn']].to_numpy()
        j = a[['jE','jN']].to_numpy()
        groups = [i for i in a.groupby('origin').indices.values() if len(i)>=5]
        rms = [np.sqrt(np.mean([np.sum(z[i].mean(0)**2) for i in groups])) for z in [j,xy]]
        check = expected[name]['field']['spatial']
        np.testing.assert_allclose(rms,[check['J'],check['T']],atol=1.e-7,rtol=0)
        q = dict(total=len(a),field_n=len(groups),field_objects=sum(map(len,groups)),rms=rms,stats=stat(xy,v))
        for mag in (21,22):
            h = a.r.between(mag,mag+1,inclusive='left').to_numpy()
            q[str(mag)] = stat(xy[h],v[h])
        if name=='Gaia':
            assert len(a)==1612 and len(groups)==30
            q['projection'] = _gaia(old,a,base)
        out[name] = q
    return out


def _ll(vec):
    x,y,z = vec
    return float(np.rad2deg(np.arctan2(y,x))%360),float(np.rad2deg(np.arctan2(z,np.hypot(x,y))))


def _field(a,center):
    """First and second magnitude intervals receive -1 and +1 total weight in the difference."""
    w = np.ones(len(a))/len(a)
    ordinary = group(a,w,center)
    repeated = group(pd.concat([a,a],ignore_index=True),np.tile(.5*w,2),center)
    for col in ['motion','full']:
        np.testing.assert_allclose(ordinary[col],repeated[col],atol=1.e-10)
    f = a.r.ge(22).to_numpy(bool)
    result = dict(n=len(a),bright=int((~f).sum()),faint=int(f.sum()),partitions=a.partition.nunique(),
                  mean=ordinary,single=int(a.runs.eq(1).sum()))
    if min(sum(f),sum(~f))>=2:
        result['contrast'] = group(a,f/f.sum()-(~f)/(~f).sum(),center)
    return result


def examples(cat):
    cols = 'physical_id ra dec r runs component origin pointlike sd6 star reference_used competition held holdout_reference spec'.split()
    chunks = []
    for a in cat.iter_parts(columns=cols):
        use = (candidates(a)&a.spec.eq(False)&a.r.between(21.,23.,inclusive='left')
               &a.status.isin(['processed','partial','no_local']))
        if use.any():
            chunks.append(a.loc[use,'physical_id ra dec r runs component origin partition'.split()])
    if not chunks:
        return dict(candidates=0)
    stars = pd.concat(chunks,ignore_index=True)
    assert stars.physical_id.is_unique
    out = dict(candidates=len(stars),single=int(stars.runs.eq(1).sum()),multiple=int(stars.runs.gt(1).sum()))
    # Choose by geometry and input support only. Search both sides of the closest partition boundary.
    t = stars[stars.component.eq(stars.component.value_counts().index[0])].copy()
    t = t.sort_values('physical_id').reset_index(drop=True)
    p = _basis(t.ra.values,t.dec.values)[:,0]
    origin = t.origin.value_counts().index[0]
    v = p[t.origin.eq(origin)].mean(0)
    regions = {'ordinary':v/np.linalg.norm(v)}
    if t.partition.nunique()>1:
        first = t.partition.eq(t.partition.value_counts().index[0]).to_numpy()
        dist,ix = cKDTree(p[first]).query(p[~first],k=1)
        j = int(np.argmin(dist))
        v = p[~first][j]+p[first][ix[j]]
        regions['cross'] = v/np.linalg.norm(v)
    to_read = {}
    for name,v in regions.items():
        d = np.linalg.norm(p-v,axis=1)
        selected = []
        for side in [False,True]:
            mask = t.r.ge(22).to_numpy()==side
            near = np.flatnonzero(mask)
            selected.extend(near[np.argsort(d[near],kind='stable')[:24]])
        if name=='cross':
            for side in (first,~first):
                selected.append(np.flatnonzero(side)[d[side].argmin()])
        ids = np.unique(selected)
        to_read[name] = (_ll(v),t.iloc[ids],float(np.rad2deg(2*np.arcsin(min(1.,d[ids].max()/2)))))
    target = pd.concat([r for _,r,_ in to_read.values()]).drop_duplicates('physical_id')
    requested = 'physical_id ra dec r runs component E N cov response'.split()
    rows = cat.query(physical_id=target.physical_id.to_list(),partitions=target.partition.unique(),columns=requested)
    assert rows.partition.notna().all()
    for name,(center,field,radius) in to_read.items():
        a = rows[rows.physical_id.isin(field.physical_id)]
        out[name] = _field(a,center)
        out[name]['radius_deg'] = radius
    if 'cross' in out:
        assert out['cross']['partitions']>=2
    lo,lat = to_read['ordinary'][0]
    box = ((lo-.1)%360,(lo+.1)%360,max(-90.,lat-.1),min(90.,lat+.1))
    region = cat.query(bounds=box,columns=cols)
    if len(region):
        region = region[candidates(region)&region.spec.eq(False)&region.r.between(21.,23.,inclusive='left')
                        &region.status.isin(['processed','partial','no_local'])]
    from .catalogue_v226 import skybox
    assert len(region)==int(skybox(stars,box).sum())
    out['sky_box'] = dict(bounds=box,n=len(region),single=int(region.runs.eq(1).sum()) if len(region) else 0)
    return out


def run(entry):
    cat = Catalogue(entry)
    return dict(release=cat.signature,production=examples(cat),history=history(cat.root.parent))


def main():
    if not os.environ.get('SLURM_JOB_ID') or not __debug__:
        raise RuntimeError('use a compute allocation with assertions enabled')
    d = Path(os.environ['PSCRATCH'])/'deep-proper-motion/v2.27'
    results = run(d/'release.json')
    path = d/'public/groups.json'
    tmp = path.with_suffix('.writing')
    def convert(x):
        return x.tolist() if isinstance(x,(np.ndarray,np.generic)) else x
    tmp.write_text(json.dumps(results,default=convert,allow_nan=False,indent=2)+'\n')
    tmp.replace(path)
    print('groups verified',results['production']['candidates'],results['history']['Gaia']['projection'],flush=True)


if __name__=='__main__':
    main()
