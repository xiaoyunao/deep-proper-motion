"""Signed J occupancy versus scan geometry and historical same-component opportunities.

Fine-centre masks are integral masks, never a replacement for source coordinates
or membership. Only the 0.05 degree grid has a historical opportunity stencil.
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import resource
import time

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from numba import njit

from .io import digest, read_summary

GEOMETRY = '1c3af9b33406ece5ff6deea28e1b2a34a26f340e094a26d6980d31846ec67a4f'
METRICS = ('registered','scan','regfinite','finite','joint','primary','loose','hq')
OPPORTUNITY = ('opportunity','opportunity_multi','joint_opportunity','primary_opportunity',
               'loose_opportunity','hq_opportunity')
NP20 = 64800 * 400
PLAN = 'v2.4/joint/registration/private_full_coordinate_plan.json'


@njit(nogil=True)
def occupancy(mask, a, d, finite, zone, joint, primary, loose, high):
    # Same tile convention as production_area_v27. OR is exact across shards.
    for i in range(len(a)):
        if not finite[i] or zone[i] % 2 == 0:
            continue
        x = a[i] % 360
        y = d[i] + 90.
        if not (0 <= x < 360 and 0 <= y <= 180):
            raise ValueError('non-spherical finite coordinate')
        u, v = int(40*x), min(7199,int(40*y))
        p = (u//40 + 360*(v//40))*1600 + 40*(v%40) + u%40
        flags = 1
        if zone[i]==3:
            flags |= 2
            if joint[i]:flags |= 4
            if primary[i]:flags |= 8
            if loose[i]:flags |= 16
            if high[i]:flags |= 32
        mask[p] |= flags


def snapshot(p):
    x=p.stat()
    return [x.st_dev,x.st_ino,x.st_size,x.st_mtime_ns,x.st_ctime_ns]


def source_masks(root, parts, ncpu):
    # Per-worker private OR arrays. No sort, shuffle, spill or full-row read.
    names=['ra_deg','dec_deg','pm_e','scan_zone','main_joint','primary_sample','loose','high_quality']
    def worker(seq):
        result=np.zeros(4*NP20,np.uint8)
        for i in seq:
            p=root/'index'/f'{i:02}.parquet'
            meta=parts[i]
            start=snapshot(p)
            assert meta['bytes']==start[2] and read_summary(p.with_suffix('.json'))==meta
            counts=np.zeros(6,np.int64)
            for q in pq.ParquetFile(p).iter_batches(batch_size=262144,columns=names,use_threads=False):
                cols={name:q.column(j) for j,name in enumerate(q.schema.names)}
                def values(name):
                    return cols[name].to_numpy(zero_copy_only=False)
                finite=cols['pm_e'].is_valid().to_numpy(zero_copy_only=False)
                zone=values('scan_zone')
                flags=[cols[c].fill_null(False).to_numpy(zero_copy_only=False) for c in names[4:]]
                assert cols['scan_zone'].null_count==0
                counts += np.array([q.num_rows,finite.sum(),(finite & (zone==3)).sum(),
                                    flags[0].sum(),flags[1].sum(),flags[3].sum()],np.int64)
                occupancy(result,values('ra_deg'),values('dec_deg'),finite,zone,*flags)
            assert counts[[0,1,3,4,5]].tolist()==[meta['n'][j] for j in (0,4,5,6,7)]
            assert start==snapshot(p)
            print('area part',i,counts,flush=True)
        return result
    x=np.zeros(4*NP20,np.uint8)
    with ThreadPoolExecutor(ncpu) as pool:
        for y in pool.map(worker,[list(range(k,33,ncpu)) for k in range(ncpu)]):
            x |= y
    # Every coarse pixel contains four fine pixels. Coarsen detections, not geometry.
    sub=x.reshape(64800,20,2,20,2)
    coarse=(sub[:,:,0,:,0] | sub[:,:,0,:,1] | sub[:,:,1,:,0] | sub[:,:,1,:,1])
    return {40:x,20:coarse.ravel()}


@njit(nogil=True)
def combine(ids, lo, hi, first, last, arm, first_time, early, late, flags):
    # Original criterion: time range>0 in component and two surveys. A third
    # distinct physical run/exposure in either survey supplies multi-epoch support.
    group=early if arm==1 else late
    for j in range(len(ids)):
        p=ids[j]
        if p<0 or p>=len(flags) or first[j]<0 or first[j]>last[j] or not (lo[j]<=hi[j]):
            raise ValueError('invalid component, observation group or date')
        if flags[p]==0:first_time[p]=lo[j]
        if lo[j]!=first_time[p] or hi[j]!=lo[j]:flags[p]|=4
        if (flags[p]&arm) and group[p]!=first[j]:flags[p]|=8
        if first[j]!=last[j]:flags[p]|=8
        flags[p]|=arm
        group[p]=first[j]


def historic(base, plan_sha, ncpu):
    out=base/'v2.7/main-production/native-area-registered-20'
    assert digest(out/'mask.json')==GEOMETRY
    ticket=read_summary(out/'mask.json')['geometry']
    assert ticket['bins']==20 and ticket['plan']==plan_sha
    # Geometry index is component-major; do not combine early/late across components.
    k=NP20*4
    t=np.empty(k,float)
    early=np.empty(k,np.int32)
    late=np.empty(k,np.int32)
    flags=np.zeros(k,np.uint8)
    links={}
    for arm,name in enumerate(('early','late'),1):
        manifest=base/f'v2.4/geometry/private_{name}_20.json'
        assert digest(manifest)==ticket['inputs'][name]
        files=[out/f'{name}-{i:03}.parquet' for i in range(len(read_summary(manifest)['directories']))]
        assert len(files)>0
        def check(path):
            q=read_summary(path.with_suffix('.json'))
            sig=q['ticket']
            assert sig['scope']==GEOMETRY and sig['bins']==20 and sig['reference']==ticket['physical_reference']
            assert sig['kernel']==ticket['raster_kernel'] and q['sha']==digest(path)
            return path.name,q['sha']
        with ThreadPoolExecutor(min(6,ncpu)) as pool:
            links.update(pool.map(check,files))
        for path in files:
            for q in pq.ParquetFile(path).iter_batches(batch_size=262144,use_threads=False):
                cols=[q.column(q.schema.get_field_index(c)).to_numpy() for c in ('id','lo','hi','first_group','last_group')]
                combine(*cols,arm,t,early,late,flags)
        print('area opportunity',name,len(files),flush=True)
    components=flags.reshape(4,NP20)
    joint=np.any((components&7)==7,axis=0)
    multi=np.any(components==15,axis=0)
    return joint.astype(np.uint8)+2*multi.astype(np.uint8),links


@njit(nogil=True)
def accumulate(out, pixel, zone, occ, opp, bins, phases):
    # Split in sin(dec) exactly when a raster pixel crosses an equal-area cell edge.
    for h in range(len(pixel)):
        if not zone[h]&1:continue
        p=pixel[h]
        tile=p//(bins*bins)
        j=tile%360
        y=(tile//360-90)+(p//bins%bins)/bins
        s=np.sin(y*np.pi/180)
        n=np.sin((y+1./bins)*np.pi/180)
        a=min(119,max(0,int(60*(1+s))))
        b=min(119,max(0,int(60*(1+n))))
        bits=occ[p]
        opportunity=opp[p] if bins==20 else 0
        scan=zone[h]==3
        flags=1 | (2 if scan else 0) | (((bits if scan else bits&1))<<2)
        if opportunity&1:flags|=256
        if opportunity&2:flags|=512
        if scan and opportunity&1 and bits&4:flags|=1024
        if scan and opportunity&2:flags|=(bits&56)<<8
        for row in range(a,b+1):
            low=max(s,row/60.-1.)
            top=min(n,(row+1)/60.-1.)
            w=max(0.,top-low)*180./np.pi/bins
            cell=j+360*row
            for z in range(out.shape[1]):
                if flags&(1<<z):out[cell,z]+=w
        if bins==20:
            # Four interleaved lattice phases supply a sampling sensitivity, not an independent CI.
            idx=p%2+2*((p//20)%2)
            if opportunity&1:phases[idx,0]+=4*(n-s)*180./np.pi/bins
            if opportunity&2:phases[idx,1]+=4*(n-s)*180./np.pi/bins


def integrate(geom, bins, occ, opp):
    from .closure_scope_v210 import locate
    keys=METRICS+(OPPORTUNITY if bins==20 else ())
    result=np.zeros((43200,len(keys)))
    phases=np.zeros((4,2))
    tiles=np.flatnonzero(np.diff(geom[5]))
    stride=bins*bins
    for i in range(0,len(tiles),250):
        active=tiles[i:i+250]
        tile=np.repeat(active,stride)
        sub=np.arange(len(tile))%stride
        a=tile%360+(sub%bins+.5)/bins
        d=tile//360-90+(sub//bins+.5)/bins
        zone=locate(a,d,*geom)
        accumulate(result,tile*stride+sub,zone,occ,opp,bins,phases)
    assert np.all(result>=0) and np.all(result<=1080/np.pi/360+1.e-9)
    return dict(zip(keys,result.T)),phases


def run(base):
    from .accept_index_v223 import save, RELEASE
    from .closure_scope_v210 import read_scope
    start=time.monotonic()
    root=base/'v2.23'
    receipts=root/'receipts'
    index=receipts/'index.json'
    old=base/'v2.10/scope/scope.json'
    assert digest(old)==read_summary(base/'v2.10/release.json')['scope']
    scope=read_summary(old)
    assert digest(base/'cache/window_flist.fits')==scope['ticket']['geometry']
    assert digest(base/PLAN)==scope['ticket']['plan']
    parts=read_summary(index)['parts']
    assert len(parts)==33
    for i,m in enumerate(parts):
        assert m['signature'][:2]==[RELEASE,scope['parts'][f'{i}.parquet']]
    signature=dict(release=RELEASE,scope=digest(old),index=digest(index),opportunity=GEOMETRY,
                   script=digest(Path(__file__)))
    ticket=receipts/'area.json'
    cells=receipts/'area.csv.gz'
    if ticket.is_file():
        prior=read_summary(ticket)
        assert signature==prior['inputs'] and digest(cells)==prior['grid_sha256']
        print('area verified, reuse',flush=True)
        return
    ncpu=min(12,int(os.environ['NCPU']))
    opportunity,links=historic(base,scope['ticket']['plan'],ncpu)
    print('area geometry',time.monotonic()-start,flush=True)
    geom=read_scope(base)
    masks=source_masks(root,parts,ncpu)
    maps={'cell':np.arange(43200)}
    totals={}
    for bins in (20,40):
        values,phases=integrate(geom,bins,masks[bins],opportunity)
        sums={k:float(x.sum()) for k,x in values.items()}
        totals[str(bins)]=sums
        print('area',bins,sums,flush=True)
        ref=scope['area'][str(bins)]
        assert abs(sums['registered']-ref['registered'])<1.e-6
        assert abs(sums['scan']-ref['inside'])<1.e-6
        if bins==20:
            assert abs(sums['opportunity']-12821.13155170675)<1.e-6
            assert abs(sums['opportunity_multi']-12779.813768134209)<1.e-6
            assert np.allclose(phases.mean(axis=0),[sums['opportunity'],sums['opportunity_multi']],rtol=0,atol=1.e-6)
            sensitivity=phases.tolist()
        for key,x in values.items():maps[key+str(bins)]=x
    partial=cells.with_suffix('.partial')
    pd.DataFrame(maps).to_csv(partial,index=False,float_format='%.12g',compression='gzip')
    partial.replace(cells)
    delta={k:totals['40'][k]-totals['20'][k] for k in METRICS}
    save(ticket,dict(inputs=signature,historical_shards=len(links),sqdeg=totals,
                     fine_minus_coarse=delta,interleaved_doubled_spacing=sensitivity,
                     seconds=time.monotonic()-start,peak_linux_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                     grid_sha256=digest(cells)))
    print('area completed',time.monotonic()-start,flush=True)


if __name__=='__main__':
    if not os.getenv('SLURM_JOB_ID') or not __debug__:raise RuntimeError('Slurm, checked Python required')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
