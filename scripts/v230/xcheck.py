"""Frozen sparse sightlines in one projected pass over Xiao V3. No rematching."""
import numpy as np,pandas as pd, json, os
from pathlib import Path
from astropy.io import fits
from scipy.spatial import cKDTree
from test_v228_pairs import sha
from v228_reverse import sky
assert __debug__ and os.getenv('SLURM_JOB_ID')
b=Path(os.environ['b']);v=Path(os.environ['v']);out=v/'public/yield'
meta=json.loads((out/'inputs.json').read_text())
q=v/'trace'/'target.parquet'
assert sha(q)==(v/'trace'/'target.sha').read_text()
d=pd.read_parquet(q);d=d.loc[d.series=='v230'].reset_index(drop=True)
assert d.q.is_unique and len(d)==1731
files=[b/'v2.4/joint/assessment/qso/private_final_spectral_pairing.parquet',b/'v2.6/private_spectra/incremental_three.parquet']
col=['xiao_external','xiao_pm_e','xiao_pm_n','ra','dec']
old=pd.read_parquet(files[0],columns=col).reset_index(drop=True)
extra=pd.read_parquet(files[1],columns=col+['q']).set_index('q')
x=pd.concat([old,extra],verify_integrity=True).loc[d.q.to_numpy(dtype=int)].reset_index(drop=True)
np.testing.assert_array_equal(d[['ra','dec']],x[['ra','dec']])
xid=x.xiao_external.fillna(-1).astype('int64').values
X=np.isfinite(x.xiao_pm_e+x.xiao_pm_n).values
assert np.array_equal(X,d.quad.isin(['both','onlyX']))
assert np.array_equal(X,xid>=0)
cat=Path(os.environ['XIAO'])
stamp=cat.stat()
assert stamp.st_size==46955050560
unit=sky(d.ra.values,d.dec.values)
tree=cKDTree(unit)
u=np.floor(d.ra.values*20%7200).astype(int)
w=np.floor((90+d.dec.values)*20).astype(int)
near=np.zeros((3600,7200),dtype=bool)
for i in [-1,0,1]:
    for j in [-1,0,1]:near[(w+i).clip(0,3599),(u+j)%7200]=1
assert np.max(abs(d.dec))<85
chunks=[]
def scan():
    with fits.open(cat,memmap=True,character_as_bytes=True) as hdus:
        rows=hdus[1].data
        assert len(rows)==268314513
        for start in range(0,len(rows),600000):
            a=rows[start:start+600000]
            ra,dec=(a[k].astype(float) for k in ('RA','DEC'))
            ok=np.flatnonzero(np.isfinite(ra+dec)&(abs(dec)<=90))
            ids=ok[near[np.floor((dec[ok]+90)*20).astype(int).clip(0,3599),np.floor(ra[ok]*20%7200).astype(int)]]
            if not len(ids):continue
            xy=sky(ra[ids],dec[ids])
            hit=tree.sparse_distance_matrix(cKDTree(xy),2*np.sin(np.radians(1.31/7200)),output_type='ndarray')
            if not len(hit):continue
            which=ids[hit['j']]
            small=a[which]
            t=pd.DataFrame(dict(i=hit['i'],row=which+start,dist=np.degrees(2*np.arcsin(hit['v']/2))*3600,source=np.char.strip(small['PM_SOURCE'].astype('U12'))))
            for k in ['PMRA','PMDEC','PMRA_ERR','PMDEC_ERR','MJD_SDSS','MJD_DESI','TIME']:
                t[k]=small[k].astype(float)
            chunks.append(t)
cache=v/'trace/xcheck.parquet'
if cache.exists():
    assert sha(cache)==cache.with_suffix('.sha').read_text()
    h=pd.read_parquet(cache)
else:
    scan()
    assert cat.stat().st_mtime_ns==stamp.st_mtime_ns
    h=pd.concat(chunks,ignore_index=True)
    h.to_parquet(cache,index=False)
    cache.with_suffix('.sha').write_text(sha(cache))
print('counts',len(h),h.groupby('source').size().to_dict(),flush=True)
old=h[h.row==xid[h.i]].sort_values('i')
assert len(old)==X.sum() and old.source.eq('DESI').all() and old.dist.max()<=1.000001
np.testing.assert_allclose(old[['PMRA','PMDEC']].values,x.loc[X,['xiao_pm_e','xiao_pm_n']].values,atol=1e-8,rtol=0)
assert old.PMRA_ERR.gt(0).all() and old.PMDEC_ERR.gt(0).all()
m=h[h.source=='DESI'].sort_values(['i','dist'])
order=m.groupby('i').cumcount()
second=m[order==1].set_index('i').dist
first=m[order==0].set_index('i').dist
d['accepted']=X
d['sep']=old.set_index('i').dist
d['published_span']=old.set_index('i').TIME
d['time_known']=d.accepted&np.isfinite(old.set_index('i').MJD_SDSS.reindex(d.index)+old.set_index('i').MJD_DESI.reindex(d.index))
d['multiple']=d.index.isin(second.index)
d['crowded']=d.index.isin((second-first).loc[lambda z:z<=.3].index)
d['nearDESI']=first.reindex(d.index).le(1.)
d['nearGaia']=d.index.isin(h.loc[h.source.str.upper().str.startswith('GAIA')&h.dist.le(1.),'i'])
assert h.source.str.upper().str.startswith('GAIA').sum()==29
d['gaia_noX']=d.nearGaia&~d.accepted
d['nearGaia131']=d.index.isin(h.loc[h.source.str.upper().str.startswith('GAIA'),'i'])
d['notmatched']=d.nearDESI&~d.accepted
d['alternate']=d.multiple&d.accepted
d['accepted_blend']=d.crowded&d.accepted
d['n']=1
assert not d.accepted_blend.any()
for name,cols in [('sample',['region','band']),('side',['region','quad'])]:
    u=d.groupby(cols)
    t=u['n accepted nearDESI nearGaia nearGaia131 gaia_noX multiple crowded notmatched alternate accepted_blend time_known'.split()].sum()
    t['med_arcsec']=u.sep.median()
    t['p95_arcsec']=u.sep.quantile(.95)
    t['median_years']=u.published_span.median()
    t.loc[t.accepted<10,['med_arcsec','p95_arcsec','median_years']]=np.nan
    t.to_csv(out/('x_'+name+'.csv'))
print('sparse X ok',int(d.accepted.sum()),int(d.gaia_noX.sum()),int(d.alternate.sum()),int(d.notmatched.sum()))
