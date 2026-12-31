"""Cross-check the census reductions against direct masks and an independent reader.

Synthetic: PYTHONPATH=src python -B test_census228.py
On an allocated node, with real outputs under v2.28:
python -B test_census228.py --census "$v/census" [--area "$v/area"]
No writes to science data. The optional independent mode never reads PMs
for unlabelled sources. It checks retained tables and the signed counts.
"""
import argparse
from collections import Counter
import json
import os
from pathlib import Path
import tempfile

import healpy as hp
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import v228_catalogue as v
import v228_area as area


def synthetic():
    from deep_pm.catalogue_v227 import Catalogue
    from deep_pm.widescore_v227 import _keys
    n=3600
    rng=np.random.default_rng(228)
    f=pd.DataFrame({k:np.repeat(False if k in v.BOOL else 1,n) for k in v.READ})
    for name in set(v.TEXT).intersection(v.READ):
        f[name]='x'
    x=np.arange(n)
    f['physical_id']=['%064x'%j for j in x]
    f['r']=rng.choice([20.,21.,21.5,22.,22.5,23.,23.5,np.nan],n)
    f['obs_gi']=rng.choice([0.,.5,1.,1.5,2.,np.nan],n)
    f['cam']=np.where(x%5,'c4d','ksb')
    f['bands']=np.where(x%7,'r|VR','g|i')
    f['E']=f['pmra']=rng.normal(size=n)
    f['N']=f['pmdec']=rng.normal(size=n)
    f['ra_deg']=f['ra']=rng.choice([.001,359.999,120.5,240.5,180.],n)
    f['dec_deg']=f['dec']=rng.choice([-42.,-4.,1.,27.,73.3],n)
    f['en']=.05
    f['active_n']=f['active_s']=rng.integers(0,3,n)
    f['early']=2
    f['nfit']=4
    f['status']=np.array(['no_local','partial','processed'])[f.active_n]
    f['spec']=x%8==0
    f['held']=x%6==1
    f['holdout_reference']=f.held
    f['competition']=x%21==3
    f['reference_used']=x%19==5
    f['historical_role']=np.where(f.spec,'test',np.where(f.held,'galaxy','other'))
    f['star']=rng.choice([.2,.8,.98,np.nan],n)
    f['pointlike']=f['sd6']=f.star.ge(.8)
    f['sdss_runs']=f['runs']=rng.integers(1,3,n)
    f['nights']=rng.integers(1,8,n)
    f['span_years']=f['baseline']=rng.choice([9.9,10.,18.],n)
    f['lever']=rng.random(n)
    f['group_warning']=f.reference_used|f.competition|f.lever.gt(.8)|f.status.ne('processed')
    f['passes']=sum((1<<i)*mask.astype(int) for i,mask in enumerate([
            f.r.lt(23.5),f.sd6,f.star.ge(.8),~f.competition,~f.reference_used,
            f.span_years.ge(10),f.lever.lt(.95)]))
    f['layer_b']=f.passes.eq(127)
    f['layer_c']=f.layer_b&f.r.ge(21)&f.r.lt(23)
    labels=f.loc[f.spec|f.held,['physical_id','historical_role','spec']].rename(
        columns={'historical_role':'role'}).set_index('physical_id')
    for name in v.FLAGS[1:]:
        labels[name]=False
    assert labels.index.is_unique
    with tempfile.TemporaryDirectory() as root:
        root=Path(root)
        meta={}
        for name,p in zip(('p0','p1'),(f.iloc[:n//2],f.iloc[n//2:])):
            file=root/(name+'.parquet')
            p.to_parquet(file,index=False)
            meta[name]=dict(n=len(p),path=file.name,b=int(p.layer_b.sum()),c=int(p.layer_c.sum()),
                            states=dict(Counter(p.status)),sha256=v.sha(file))
        entry=root/'release.json'
        entry.write_text(json.dumps(dict(version='v2.27',n=n,parts=meta)))
        entry.with_suffix('.sha256').write_text(v.sha(entry))
        cat=Catalogue(entry)
        agg=v.Aggregates(raster=True)
        counters=Counter()
        for chunks,mat,counts,_ in v.parts(cat,list(meta),labels,2,311,_keys,raster=True):
            counters.update(counts)
            for _,tab,extra in chunks:
                assert tab.schema.names==v.SCHEMA.names
                agg.add(extra)
        assert counters['warning_errors']==0
        assert all(counters['pass_mismatch_'+str(bit)]==0 for bit in [1,2,4,8,16,32])
        agg.finish(root,counters)
        sky=pd.read_csv(root/'private_sky32.csv.gz').set_index('cell')
        pix=hp.ang2pix(32,f.ra_deg.values,f.dec_deg.values,lonlat=True)
        strict=f.sd6 & f.star.ge(.8)&f.pointlike&~(
              f.competition|f.reference_used|f.holdout_reference|f.spec|f.held)
        for layer,valid in [('A',np.ones(n,bool)),('B',f.layer_b),('C',f.layer_c)]:
            for star in (False,True):
                tag=layer if not star else 'stars'+('_'+layer if layer!='A' else '')
                take=valid & (strict if star else True)
                for i,cond in enumerate([True,f.status.eq('processed'),f.runs.ge(2),
                                         f.baseline.ge(10),f.nights.ge(2),f.nights.ge(5)]):
                    take=take & cond
                    idx=np.bincount(pix[take],minlength=12*32**2)
                    assert np.array_equal(idx[sky.index],sky[v.STEPS[i]+'_'+tag])
                    assert np.array_equal(take,v.select(f,layer,star,i))
        reg=np.load(root/'private_mask.npy',allow_pickle=False)
        for row in f.itertuples():
            a=int(row.ra_deg*40)
            d=int((row.dec_deg+90)*40)
            i=(a//40+360*(d//40))*400+((d%40)//2)*20+(a%40)//2
            assert reg[i] & 1
            if row.layer_b:assert reg[i]&2
            if row.layer_c:assert reg[i]&4
        bits=np.array([0,1|64,1|128,1|256,1|64|128,1|128|256],np.uint16)
        out=dict(zip(area.METRICS,area.masks(np.array([3]*6),bits,np.array([3,1,3,1,3,1]))))
        assert np.array_equal(out['no_full'],[0,0,1,1,0,1])
        assert np.array_equal(out['only_no_local'],[0,0,0,1,0,0])
        assert np.array_equal(out['A_multi_opp'],[0,0,1,0,1,0])
        assert np.array_equal(out['mixed_status'],[0,0,0,0,1,1])
    print('synthetic signed read, nested masks, RING32 and occupancy passed')


def real(root,work):
    ck=json.loads((root/'checks.json').read_text())
    assert ck['passed'] and ck['release']==v.RELEASE and not ck['pilot']
    assert not ck.get('additional_discrepancies')
    for name,digest in ck['aux_sha256'].items():
        path={'raster':'private_mask.npy','held':'held.json'}.get(name,name+'.csv.gz')
        assert v.sha(root/path)==digest
    assert v.sha(root/'latitude.csv')==ck['latitude_sha256']
    assert v.sha(root/'qso.parquet')==ck['qso_sha256']
    lat=pd.read_csv(root/'latitude.csv')
    for j,layer in enumerate(v.LAYERS[:3]):
        for pos in ('T','J'):
            s=lat.query('position==@pos and layer==@layer').set_index('abs_b_deg')
            assert tuple(s.loc['all',list(v.STATES)])==v.ABC[j]
            assert (s.position==pos).all() and (s.layer==layer).all()
            n=s[list(v.STATES)+['total']]
            assert np.array_equal(n.loc['all'],n.loc['<30']+n.loc['>=30'])
            assert np.array_equal(n.total,n[list(v.STATES)].sum(axis=1))
    cols=['spec','role','fresh_point','r','E','N','layer_b','sd6','star','passes']
    f=pq.read_table(root/'qso.parquet',columns=cols).to_pandas()
    assert len(f)==2325668 and f.spec.all() and Counter(f.role)==Counter(v.ROLES)
    assert np.array_equal(f.layer_b,f.passes.eq(127))
    assert np.array_equal(f.passes&4,4*f.star.ge(.8).astype(int))
    assert np.array_equal(f.passes&2,2*f.sd6.astype(int))
    for r,n,p68 in [(21,59294,5.810),(22,25595,9.706)]:
        m=f[f.fresh_point & f.r.ge(r) & f.r.lt(r+1)]
        radius=np.sqrt(m.E.values**2+m.N.values**2)
        assert len(m)==n and abs(np.percentile(radius,68)-p68)<.00051
    for ns in (32,64):
        m=pd.read_csv(root/f'private_sky{ns}.csv.gz')
        assert m.n_A.sum()==262680024 and m.n_stars.sum()==88435513
        assert m.multi_C.sum()==11027923 and m.n_C.sum()==23542832
        if work:
            report=json.loads((work/'area.json').read_text())
            p=work/f'area{ns}.csv.gz'
            assert v.sha(p)==report['sha'][str(ns)]
            g=pd.read_csv(p)
            for name,expected in area.REF.items():
                assert abs(g[name].sum()-expected)<1.e-5
    print('signed census readback passed',ck['n_parts'],ck['counts']['C_multi_full_stars'])


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--census',type=Path)
    ap.add_argument('--area',type=Path)
    a=ap.parse_args()
    if not __debug__:ap.error('checked mode required')
    if a.census:
        if not os.environ.get('SLURM_JOB_ID'):ap.error('Slurm required for science data')
        real(a.census,a.area)
    else:
        synthetic()
