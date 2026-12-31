"""Signed v2.23 footprint and observed v2.27 source support, projected to HEALPix.

Use only the census private_mask.npy emitted by its --raster pass.
Example (Slurm node with the same Python path as v2.27 plus this directory)
    python -B v228_area.py --census "$v/census" --out "$v/area"
0.05 deg centre quadrature with exact spherical rectangle areas. Each detection
sets an occupancy bit. Multiple population bits may occur together. These areas
are positive-support raster footprints, not completeness or a guarantee of a
particular precision. Sight-line classes depend on grid resolution.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import time

import healpy as hp
import numpy as np
import pandas as pd
from v228_catalogue import MASK_COLUMNS, RELEASE, check, sha, sin_b

NP20=64800*400
REF={'registered':15062.594126427877,'scan':13186.0176187256,
     'opportunity':12821.13155170654,'opportunity_multi':12779.813768133963,
     'A':12767.210886224324,'B':11180.247225287145,
     'A_multi_opp':12729.659869303252,'B_multi_opp':11156.523475377016}
AXES=['lt30','ge30','icrs_south','icrs_north','gal_south','gal_north']
OUTER=['registered','scan','opportunity','opportunity_multi']
LOCAL=['full','partial','no_local']
EXTRA=['no_full','only_no_local','only_partial','mixed_status','stars_without_full']
METRICS=OUTER+list(MASK_COLUMNS)+EXTRA+[name+'_multi_opp' for name in MASK_COLUMNS+tuple(EXTRA)]


def read(base, census):
    from deep_pm.accept_area_v223 import historic, GEOMETRY, PLAN
    from deep_pm.closure_scope_v210 import read_scope
    inp=census/'private_mask.npy'
    ck=census/'checks.json'
    c=json.loads(ck.read_text())
    check(c['passed'] and c['release']==RELEASE and c['n_parts']==2266 and not c['pilot'],
          'require a complete, signed non-pilot run')
    check(sha(Path(__file__).with_name('v228_catalogue.py'))==c['script_sha256'],'different mask generator')
    check(sha(inp)==c['aux_sha256']['raster'],'occupancy changed')
    mask=np.load(inp,allow_pickle=False,mmap_mode='r')
    check(mask.shape==(NP20,) and mask.dtype==np.uint16,'wrong 0.05 deg grid')
    sigfile=base/'v2.10/scope/scope.json'
    sig=sha(sigfile)
    check(sig=='0127a3b7d19b45b0298d218a57b284d1bfef58815950b7d7c06ff264522bf861','scope mismatch')
    ticket=json.loads(sigfile.read_text())['ticket']
    plan=sha(base/PLAN)
    check(plan==ticket['plan'] and sha(base/'cache/window_flist.fits')==ticket['geometry'],
          'unverified sky geometry')
    geom=read_scope(base)
    t=time.monotonic()
    stencil,verified=historic(base,plan,min(6,int(os.environ.get('NCPU','2'))))
    check(len(verified)==9 and len(stencil)==NP20,'historical opportunity')
    print('opportunity stencil',len(verified),'shards',round(time.monotonic()-t,2),'s',flush=True)
    rec=dict(stencil=GEOMETRY,census=sha(ck),scope=sig,occupancy=sha(inp),plan=plan,
             geometry=ticket['geometry'],n_shards=len(verified),code=sha(Path(__file__)),
             shard_set=hashlib.sha256(json.dumps(verified,sort_keys=True).encode()).hexdigest())
    return geom,mask,stencil,rec


def masks(zone,bits,stencil):
    registered=(zone&1)!=0
    scan=zone==3
    support=registered & ((stencil&1)>0)
    multiple=registered & ((stencil&2)>0)
    values={name:scan & ((bits & (1<<j))>0) for j,name in enumerate(MASK_COLUMNS)}
    check(np.array_equal(values['full']|values['partial']|values['no_local'],values['A']),
          'invalid support union')
    values['no_full']=values['A'] & ~values['full']
    values['only_no_local']=values['no_local'] & ~values['full'] & ~values['partial']
    values['only_partial']=values['partial'] & ~values['full'] & ~values['no_local']
    values['mixed_status']=sum(values[k].astype('i1') for k in LOCAL)>1
    values['stars_without_full']=values['no_full'] & values['stars']
    return [registered, scan, support, multiple, *values.values(),
            *(multiple & v for v in values.values())]


def integrate(geom,mask,stencil):
    from deep_pm.closure_scope_v210 import locate
    grid=np.zeros(NP20,np.uint8)
    totals=np.zeros((49152,len(METRICS)))
    cuts=np.zeros((len(AXES),len(METRICS)))
    phase=np.zeros((4,len(METRICS)))
    tiles=np.flatnonzero(np.diff(geom[5]))
    for start in range(0,len(tiles),700):
        tile=np.repeat(tiles[start:start+700],400)
        sub=np.arange(len(tile))%400
        ra=tile%360+(sub%20+.5)/20
        dec=tile//360-90+(sub//20+.5)/20
        zone=locate(ra,dec,*geom)
        w=np.degrees(np.sin(np.radians(dec+.025))-np.sin(np.radians(dec-.025)))/20
        row=tile*400+sub
        pix=hp.ang2pix(64,ra,dec,lonlat=True)
        quadrant=sub%2+2*((sub//20)%2)
        sb=sin_b(ra,dec)
        ix=np.stack([(np.abs(sb)>=.5).astype(int),2+(dec>=0),4+(sb>=0)])
        for j,take in enumerate(masks(zone,mask[row],stencil[row])):
            if j<4:
                grid[row] |= take.astype(np.uint8)<<j
            if not take.any():
                continue
            mass=w[take]
            totals[:,j]+=np.bincount(pix[take],mass,minlength=len(totals))
            phase[:,j]+=4*np.bincount(quadrant[take],mass,minlength=4)
            for k,labels in enumerate(ix):
                cuts[:,j]+=np.bincount(labels[take],mass,minlength=len(AXES))
    return totals,cuts,phase,grid.reshape(64800,20,20)


def run(base,census,out):
    start=time.monotonic()
    check(not out.exists(),'need a fresh area directory')
    geom,mask,stencil,signature=read(base,census)
    total,lat,phase,grid=integrate(geom,mask,stencil)
    counts=total.sum(axis=0)
    np.testing.assert_allclose(phase.mean(axis=0),counts,atol=1.e-6,rtol=0.)
    for row in range(0,len(AXES),2):
        np.testing.assert_allclose(lat[row:row+2].sum(axis=0),counts,atol=1.e-6,rtol=0.)
    for name,v in REF.items():
        check(abs(counts[METRICS.index(name)]-v)<1.e-6,'old registered sum mismatch: '+name)
    out.mkdir(mode=0o700,exist_ok=False)
    raster=out/'private_opportunity.npy'
    np.save(raster,grid,allow_pickle=False)
    outputs={'grid':sha(raster)}
    ring={}
    for ns in (64,32):
        if ns==32:
            parent=hp.ang2pix(32,*hp.pix2ang(64,np.arange(49152)))
            coarse=np.zeros((12288,len(METRICS)))
            np.add.at(coarse,parent,total)
            total=coarse
        np.testing.assert_allclose(counts,total.sum(axis=0),atol=1.e-6,rtol=0.)
        sky=pd.DataFrame(total,columns=METRICS,copy=True)  # suppression must not mutate the RING64 area used for coarsening
        sky.index.name='cell'
        summary=pd.read_csv(census/f'private_sky{ns}.csv.gz').set_index('cell')
        check(summary.n_A.sum()==262680024 and summary.spec.sum()==2325668 and
              summary.fresh_point.sum()==195889 and summary.index.is_unique,'invalid count map')
        cell=summary.reindex(sky.index,fill_value=0)
        data={}
        for name in ('n_A','n_stars','spec','fresh_point','held','strict_held','none_A'):
            q=cell[name].values
            data[name]=[]
            for lo,hi in ((0,1),(1,10),(10,30),(30,100),(100,np.inf)):
                yes=(q>=lo)&(q<hi)
                co=total[yes].sum(axis=0)
                row=dict(lower=lo,cells=int(yes.sum()),n_A=int(cell.n_A[yes].sum()),
                         stars=int(cell.n_stars[yes].sum()))
                row.update({k:float(co[METRICS.index(k)]) for k in
                    ('registered','scan','opportunity_multi','A','full','no_full','only_no_local',
                     'A_multi_opp','stars_multi_opp','no_full_multi_opp')})
                data[name].append(row)
        ring[str(ns)]=data
        # A plate containing a single validation object should not reveal that
        # object's sub-pixel location. Publish no subgrid or object coordinates.
        for col in ('spec','fresh_point','strict_held'):
            sky.loc[cell[col]<10,[col,col+'_multi_opp']]=np.nan
        check(np.isfinite(total).all(),'masked export changed physical area')
        dst=out/f'area{ns}.csv.gz'
        sky.to_csv(dst,float_format='%.10g',compression={'method':'gzip','mtime':0})
        outputs[str(ns)]=sha(dst)
    def dct(row):
        return dict(zip(METRICS,map(float,row)))
    report=dict(source=signature,method='0.05 deg centres, RING; grid rows of exact spherical area. '
       'A and subsets require scan zone 3. Suffix _multi_opp also requires historical two-arm, '
       'multi-group opportunity within one component. Overlapping occupancy masks may coexist. '
       'No claim of astrophysical completeness. Interleaved phases measure quadrature sensitivity.',
       total=dct(counts),latitude={n:dct(x) for n,x in zip(AXES,lat)},phase=[dct(x) for x in phase],
       count_strata=ring,sha=outputs,elapsed_s=time.monotonic()-start,
       peak_linux_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    with (out/'area.json').open('x') as f:
        json.dump(report,f,sort_keys=True,indent=2,allow_nan=False)
        f.write('\n')
    print('area done',report['elapsed_s'],report['peak_linux_kib'],report['total'],flush=True)


if __name__=='__main__':
    os.umask(0o077)
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--census',required=True,type=Path)
    p.add_argument('--out',required=True,type=Path)
    args=p.parse_args()
    check(os.getenv('SLURM_JOB_ID') and __debug__,'use a Slurm node and checked Python')
    b=Path(os.environ['PSCRATCH'])/'deep-proper-motion'
    args.out.resolve().relative_to((b/'v2.28').resolve())
    run(b,args.census,args.out)
