"""Exact scan polygons at each catalogue coordinate, separate from membership and PM mode."""
from pathlib import Path
import os
import duckdb
import numpy as np
import pandas as pd
from numba import njit
from astropy.io import fits
from .footprint_raster_v24 import sdss_geometry,sdss_window_mask
from .alias_closure_v25 import literal
from .io import digest,read_summary,save_json
from .closure_sample_v210 import BASE
from .production_science_v27 import science_projection

@njit(cache=True)
def index_bounds(bounds,bins):
    counts=np.zeros(64800*bins*bins+1,np.int64)
    for l,r,b,t in bounds:
        for i in range(b,t+1):
            for j in range(l,r+1):
                counts[1+i*360*bins+j%(360*bins)]+=1
    ptr=counts.cumsum()
    pos=ptr.copy()
    idx=np.empty(ptr[-1],np.int32)
    for k in range(len(bounds)):
        l,r,b,t=bounds[k]
        for i in range(b,t+1):
            for j in range(l,r+1):
                z=i*360*bins+j%(360*bins)
                idx[pos[z]]=k
                pos[z]+=1
    return ptr,idx

@njit(cache=True)
def locate(ra,dec,ptr,idx,normals,cuts,boxes,bp,bi,bins):
    result=np.zeros(len(ra),np.int8)
    for k in range(len(ra)):
        a=ra[k]%360
        d=dec[k]
        if not np.isfinite(a+d) or abs(d)>90:
            continue
        key=int(a)+360*min(179,int(d+90))
        for i in range(bp[key],bp[key+1]):
            w,e,s,n=boxes[bi[i]]
            if (a-w)%360<e-w and s<=d<n:
                result[k]=1
                break
        rad=np.pi/180
        x=np.cos(a*rad)*np.cos(d*rad)
        y=np.sin(a*rad)*np.cos(d*rad)
        z=np.sin(d*rad)
        cell=int(a*bins)+360*bins*min(180*bins-1,int((d+90)*bins))
        for i in range(ptr[cell],ptr[cell+1]):
            j=idx[i]
            valid=True
            for h in range(4):
                if normals[j,h,0]*x+normals[j,h,1]*y+normals[j,h,2]*z<cuts[j,h]-1.e-12:
                    valid=False
                    break
            if valid:
                result[k]+=2
                break
    return result

def polygons(b,entries):
    with fits.open(b/'cache/window_flist.fits') as f:
        data=f[1].data
        columns=['NODE','INCL','MU_START','MU_END','NU_START','NU_END','TAI']
        sel=sdss_window_mask(data,301)
        u,n,c,r,_,good=sdss_geometry({col:data[col][sel] for col in columns})
    u,n,c,r=u[good],n[good],c[good],r[good]+1.e-10
    a=np.degrees(np.arctan2(u[:,1],u[:,0]))%360
    d=np.arcsin(u[:,2].clip(-1,1))
    dx=np.where(abs(d)+r>=np.pi/2,180,np.degrees(np.arcsin((np.sin(r)/np.cos(d)).clip(-1,1))))
    bins=4
    limits=np.column_stack([a-dx,a+dx,np.maximum(0,90+np.degrees(d-r)),np.minimum(180-1.e-8,90+np.degrees(d+r))])
    ptr,idx=index_bounds(np.floor(limits*bins).astype(int),bins)
    boxes=np.array([[*e['spec']['ra'],*e['spec']['dec']] for e in entries],float)
    bp,bi=index_bounds(np.floor(boxes+[0,-1.e-9,90,90-1.e-9]).astype(int),1)
    return ptr,idx,n,c,boxes,bp,bi,bins

def coverage(geom,bins):
    areas=np.zeros(4)
    boxes=geom[4]
    tiles=np.flatnonzero(np.diff(geom[5]))
    for start in range(0,len(tiles),200):
        tile=np.repeat(tiles[start:start+200],bins*bins)
        sub=np.arange(len(tile))%(bins*bins)
        a=tile%360+(sub%bins+.5)/bins
        d=tile//360-90+(sub//bins+.5)/bins
        zone=locate(a,d,*geom)
        area=np.degrees(np.sin(np.radians(d+.5/bins))-np.sin(np.radians(d-.5/bins)))/bins
        areas+=np.bincount(zone,area,minlength=4)
    return dict(registered=sum(areas[[1,3]]),inside=areas[3],outside=areas[1])

def arrow_zone(ra,dec):
    import pyarrow as pa
    return pa.array(locate(ra.to_numpy(),dec.to_numpy(),*GEOM))

def register(db,geom):
    global GEOM
    GEOM=geom
    db.create_function('scan_zone',arrow_zone,['DOUBLE','DOUBLE'],'TINYINT',type='arrow')

def read_scope(b):
    entries=read_summary(b/'v2.4/joint/registration/private_full_coordinate_plan.json')['cores']
    return polygons(b,entries)

def run(b):
    w=b/'v2.10/scope'
    w.mkdir(exist_ok=True)
    prod=b/'v2.7/main-production'
    arc=prod/'closure/science-readback'
    rel=b/'v2.9'
    assert digest(rel/'release.json')==BASE
    change=rel/'adopted/v2.8/adoption/amendments.duckdb'
    assert digest(change)==read_summary(rel/'release.json')['amendment_database']
    plan=b/'v2.4/joint/registration/private_full_coordinate_plan.json'
    entries=read_summary(plan)['cores']
    geom=polygons(b,entries)
    ticket=dict(release=BASE,code=digest(Path(__file__)),geometry=digest(b/'cache/window_flist.fits'),
                plan=digest(plan),keys=digest(arc/'key_partitions.json'))
    print('polygons',len(geom[2]),flush=True)
    area={str(j):coverage(geom,j) for j in (20,40)}
    print(area,flush=True)
    with duckdb.connect() as db:
        db.execute("SET threads=32")
        db.execute("SET memory_limit='200GB'")
        db.execute("SET temp_directory=?",[os.environ["TMPDIR"]])
        db.execute('SET preserve_insertion_order=false')
        register(db,geom)
        db.execute(f'ATTACH {literal(change)} AS changed (READ_ONLY)')
        keys=read_summary(arc/'key_partitions.json')
        db.register('entries',pd.DataFrame({'origin':[e['core'] for e in entries]}))
        outputs={}
        for k in range(33):
            target=w/f'{k}.parquet'
            proof=target.with_suffix('.json')
            if proof.exists() and read_summary(proof)['ticket']==ticket and digest(target)==read_summary(proof)['sha']:
                outputs[target.name]=digest(target)
                continue
            extra="""sdss_runs, nsc_nights, coalesce(len(sdss_native_types),0)>0 AS has_sdss_type,
                      nsc_span_years IS NOT NULL AS nsc_member, phot_only_r_count, has_neighbour_competition"""
            if k==32:
                sql=f"SELECT s.*,x.* EXCLUDE(physical_id) FROM ({science_projection('changed.additions')}) s JOIN (SELECT physical_id,{extra} FROM changed.additions) x USING(physical_id)"
            else:
                p=arc/f'{k}.parquet'
                assert digest(p)==read_summary(p.with_suffix('.json'))['sha256']
                paths=[str(prod/'origins'/(i+'.parquet')) for i, in db.sql(f'SELECT origin FROM entries WHERE hash(origin)%32={k}').fetchall()]
                ks=[str(arc/f) for f in keys if ('/bucket='+str(k)+'/') in f]
                for file in ks:
                    assert digest(Path(file))==keys[str(Path(file).relative_to(arc))]
                db.read_parquet(paths).create_view('src',replace=True)
                db.read_parquet(ks).create_view('owners',replace=True)
                sql=f"""SELECT s.*,x.* EXCLUDE(physical_id) FROM read_parquet({literal(p)}) s
                    ANTI JOIN changed.aliases a ON s.physical_id=a.previous_id JOIN
                    (SELECT physical_id,{extra} FROM src SEMI JOIN owners USING(physical_id,origin)) x
                    ON s.physical_id=x.physical_id"""
            partial=target.with_suffix('.tmp')
            db.execute(f"""COPY (SELECT physical_id,scan_zone(ra_deg,dec_deg) AS zone,mode,status,r,
                     span_years,se_e,se_n,sdss_runs,nsc_nights,has_sdss_type,nsc_member,
                     phot_only_r_count,has_neighbour_competition,
                     CASE WHEN holdout_reference AND NOT reference_used AND reference_count=1 AND pm_e IS NOT NULL
                        THEN struct_pack("ra":=ra_deg,"dec":=dec_deg,"e":=pm_e,"n":=pm_n,"grp":=dominant_group) END AS held
                     FROM ({sql})) TO {literal(partial)} (FORMAT PARQUET,COMPRESSION ZSTD)""")
            partial.replace(target)
            outputs[target.name]=digest(target)
            save_json(proof,dict(ticket=ticket,sha=outputs[target.name]))
            print('scope',k,flush=True)
        db.read_parquet([str(w/p) for p in outputs]).create_view('all_scopes')
        rows=db.sql("""SELECT zone,mode,status,case when r is null then 'unknown' when r<21 then 'bright'
                     when r<22 then '21' when r<23 then '22' else '23' end mag,
                     count(*) n,sum((sdss_runs>0)::int) early,sum(nsc_member::int) late,
                     sum(has_sdss_type::int) early_type,sum((phot_only_r_count>0)::int) phot_only,
                     sum(has_neighbour_competition::int) crowded,sum((span_years<1/365.25)::int) subday,
                     approx_quantile(se_e,[.16,.5,.84]) e,approx_quantile(se_n,[.16,.5,.84]) north
                     FROM all_scopes GROUP BY ALL ORDER BY 1,2,3,4""").fetchdf()
        assert rows.n.sum()==902921192
        save_json(w/'scope.json',dict(ticket=ticket,area=area,parts=outputs,rows=rows.astype(object).where(rows.notna(),None).to_dict('records')))
if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    run(Path(os.environ['PSCRATCH'])/'deep-proper-motion')
