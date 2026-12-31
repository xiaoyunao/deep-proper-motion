"""Evaluate the measured visit polygons at sparse, fixed external positions.
No nearest-object inference, PM observables, or default global depth.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import os,json
from scipy.spatial import cKDTree
from astropy.io import fits
from deep_pm.footprint_raster_v24 import sdss_geometry,sdss_window_mask,chip_geometry
from v228_reverse import sky,S
from test_v228_pairs import sha
from concurrent.futures import ThreadPoolExecutor

def evaluate(geometry):
    centers,normals,cuts,radii,mjd,ok=geometry
    valid=np.flatnonzero(ok)
    dist,j=tree.query(centers[valid],distance_upper_bound=.1)
    inside=valid[dist<=radii[valid]+1.e-9]
    if not len(inside):return np.array([],int),np.array([],int),np.array([]),np.array([])
    hits=tree.query_ball_point(centers[inside],radii[inside]+1.e-9)
    k=np.repeat(inside,[len(h) for h in hits])
    i=np.concatenate(hits).astype(int)
    edge=(np.einsum('kji,ki->kj',normals[k],tree.data[i])-cuts[k]).min(1)
    m=edge>=-1.e-12
    return k[m],idx[i[m]],edge[m]*S,mjd[k[m]]

def early(path):
    sig=sha(path)
    assert sig==json.loads((b/'v2.10/scope/scope.json').read_text())['ticket']['geometry']
    out=[]
    with fits.open(path,memmap=True) as inp:
        tab=inp[1].data
        for start in range(0,len(tab),65536):
            data=tab[start:start+65536]
            mask=sdss_window_mask(data,301)
            cols='NODE INCL MU_START MU_END NU_START NU_END TAI'.split()
            k,q,edge,tt=evaluate(sdss_geometry({n:data[n][mask] for n in cols}))
            if not len(k):continue
            run=np.array(data['RUN'][mask][k],int)
            out.append(pd.DataFrame(dict(q=q,edge_arcsec=edge,tt=tt,survey='SDSS',detector_id=data['CAMCOL'][mask][k].astype(int),
                       field=data['FIELD'][mask][k].astype(int),exposure_id=['SDSS:'+str(j) for j in run],instrument='APO',band='r')))
    return pd.concat(out,ignore_index=True)

def compute(par):
    path,z=par
    if not path.is_file():return None
    assert sha(path)==z
    d=pd.read_parquet(path,use_threads=False)
    k,q,edge,tt=evaluate(chip_geometry(d))
    f=d.iloc[k]
    return pd.DataFrame(dict(q=q,edge_arcsec=edge,tt=tt,survey='NSC',detector_id=f.ccdnum.to_numpy(int),
                         exposure_id='NSC:'+f.exposure.to_numpy(str).astype(object),instrument=f.instrument.to_numpy(str),band=f['filter'].to_numpy(str)))

def late(root):
    manifest=root/'private_chip_manifest.json'
    if not manifest.exists():return pd.DataFrame(),dict(nfiles=0,missing=True)
    m=json.loads(manifest.read_bytes())
    paths=[]
    for z in m['parts']:
        a0,a1,d0,d1=z['cell']
        dd=(dec>=d0-2)&(dec<=d1+2)
        margin=2/np.maximum(np.cos(np.radians(abs(dec)+2)),1.e-4)
        dd&=abs((ra-.5*(a0+a1)+180)%360-180)<=.5*(a1-a0)+margin
        if not dd.any():continue
        paths.append((root/('_'.join(f'{x:g}' for x in z['cell'])+'.parquet'),z['sha256']))
    if m['noncanonical_centres']:paths.append((root/'private_noncanonical_centres.parquet',m['noncanonical_sha256']))
    with ThreadPoolExecutor(min(4,int(os.environ.get('NCPU',2)))) as pool:
        data=list(pool.map(compute,paths))
    available=[x for x in data if x is not None and len(x)]
    return (pd.concat(available,ignore_index=True) if available else pd.DataFrame()),dict(nfiles=len(data),missing=sum(x is None for x in data),manifest_sha=sha(manifest))

if __name__=='__main__':
    b=Path(os.environ['b'])
    assert __debug__ and os.getenv('SLURM_JOB_ID')
    root=Path(os.environ['v'])/'trace'
    assert sha(root/'target.parquet')==(root/'target.sha').read_text()
    x=pd.read_parquet(root/'target.parquet').drop_duplicates('q')
    ra,dec,idx=x.ra.to_numpy(),x.dec.to_numpy(),x.q.to_numpy()
    tree=cKDTree(sky(ra,dec))
    e=early(b/'cache/window_flist.fits')
    l,info=late(b/'v2.4/chips')
    z=pd.concat([e,l],ignore_index=True)
    p=root/'geo.parquet'; z.to_parquet(p,index=False)
    note=dict(early=len(e),late=len(l),sha=sha(p),n=len(x),**info)
    print('geometry',note)
    (root/'geo.json').write_text(json.dumps(note))
