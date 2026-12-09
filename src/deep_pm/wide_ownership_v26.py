"""Full, bounded physical-member and spherical-position closure of the signed footprint."""
import argparse
import inspect
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import os
from pathlib import Path

import duckdb
import healpy as hp
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.spatial import cKDTree

from .alias_closure_v25 import literal
from .exposure_catalogues import coordinates
from .io import digest, save_json
from .paper_readout_v25 import CLOSURE
from .reference_visits_v26 import read
from .wide_ownership_input_v26 import checked, database, draft, finish, inputs_task, signature


def parquet(paths):
    if not paths:
        raise ValueError("Missing expected ownership partition")
    return "read_parquet(["+",".join(literal(p) for p in paths)+"],union_by_name=true,hive_partitioning=false)"


def copy(db,query,path,partition=None):
    by="" if partition is None else f",PARTITION_BY({partition})"
    db.execute(f"COPY ({query}) TO {literal(path)} (FORMAT PARQUET,COMPRESSION ZSTD,ROW_GROUP_SIZE 32768{by})")


def stage(task):
    root,name,key,binding,args=task
    dest=root/name/key
    ticket=dict(input=binding,stage=name,code=signature([inspect.getsource(f) for f in (STAGES[name],parquet,copy)]),key=key)
    rec=checked(dest,ticket)
    if rec:
        return rec
    temp=draft(dest)
    with database(Path(os.environ["TMPDIR"])/(name+"-"+key),threads=3,gib=9) as db:
        fields=STAGES[name](db,root,key,temp,*args)
    return finish(temp,dest,ticket,**fields)


def canonical(db,root,key,temp):
    files=sorted((root/"input").glob("???/data/mb="+key+"/*.parquet"))
    db.execute("CREATE TEMP VIEW raw AS SELECT * FROM "+parquet(files))
    db.execute("""CREATE TEMP TABLE keys AS SELECT member_key,min(filename) chosen,count(*) copies,
                (max(pm_e)-min(pm_e)>1e-5 OR max(pm_n)-min(pm_n)>1e-5 OR count(DISTINCT graph)>1) state_conflict
                FROM raw GROUP BY member_key""")
    def pixel(ra,dec):
        return pa.array(hp.ang2pix(16,ra.to_numpy()%360,dec.to_numpy(),lonlat=True,nest=True),type=pa.int32())
    db.create_function("nest16",pixel,["DOUBLE","DOUBLE"],"INTEGER",type="arrow")
    if db.sql("""SELECT count(*) FROM raw WHERE epoch IS DISTINCT FROM 2015.5
              OR NOT coalesce(isfinite(pm_e+pm_n+ra+dec+se_e+se_n) AND se_e>0 AND se_n>0
              AND dec BETWEEN -90 AND 90 AND graph IS NOT NULL,false)""").fetchone()[0]:
        raise ValueError("Invalid finite ICRS state in member partition "+key)
    dest=temp/"part.parquet"
    copy(db,"""SELECT r.*,k.copies,k.state_conflict,nest16(r.ra,r.dec) AS pixel FROM raw r JOIN keys k
               ON r.member_key=k.member_key AND r.filename=k.chosen""",dest)
    count,rows,conflicts=db.sql("SELECT count(*),sum(copies),sum(state_conflict::INT) FROM keys").fetchone()
    observed=db.execute("SELECT count(*) FROM read_parquet(?)",[str(dest)]).fetchone()[0]
    if observed!=count:
        raise ValueError("Duplicate claimed physical members in the same selected source file")
    return dict(count=count,input_rows=rows,inconsistent=conflicts)


def indices(db,root,key,temp,prefixes):
    src=parquet([root/"canonical"/p/"part.parquet" for p in prefixes])
    copy(db,f"""SELECT member_key,ra,dec,pixel,pixel//32 AS tile FROM {src} ORDER BY pixel""",
         temp/"sky","tile")
    copy(db,f"""SELECT member_key,id,hash(id)%256 AS bucket FROM
              (SELECT member_key,unnest(ids) AS id FROM {src}) members""",temp/"members","bucket")
    return dict(prefixes=prefixes)


def shared(db,root,key,temp):
    paths=sorted((root/"indices").glob("???/members/bucket="+key+"/*.parquet"))
    src=parquet(paths)
    db.execute("CREATE TEMP TABLE repeated AS SELECT id FROM "+src+" GROUP BY id HAVING count(*)>1")
    copy(db,"SELECT DISTINCT member_key FROM "+src+" SEMI JOIN repeated USING(id)",temp/"part.parquet")
    return dict(shared_detections=db.sql("SELECT count(*) FROM repeated").fetchone()[0])


def baseline(db,root,key,temp,old,pixels):
    around=set(pixels)
    for p in pixels:
        around.update(int(k) for k in hp.get_all_neighbours(16,p,nest=True) if k>=0)
    children=np.array(sorted(around),dtype=int)[:,None]*64+np.arange(64)
    mapping=pd.DataFrame(dict(pixel128=hp.nest2ring(128,children.ravel()),pixel=children.ravel()//64))
    db.register("mapping",mapping)
    db.execute(f"ATTACH {literal(old)} AS m0 (READ_ONLY)")
    copy(db,"""SELECT ra_deg AS ra,dec_deg AS dec,pixel,pixel//32 AS tile FROM m0.accepted
              JOIN mapping USING(pixel128) ORDER BY pixel""",temp/"sky","tile")
    return dict(needed_pixels=len(around))


def sky(db,root,key,temp):
    p=int(key)
    around=[p,*[int(i) for i in hp.get_all_neighbours(16,p,nest=True) if i>=0]]
    region="("+",".join(map(str,around))+")"
    files=[]
    old=[]
    for tile in {k//32 for k in around}:
        files.extend(sorted((root/"indices").glob(f"???/sky/tile={tile}/*.parquet")))
        old.extend(sorted((root/"baseline/m0/sky").glob(f"tile={tile}/*.parquet")))
    points=db.sql(f"""SELECT ra,dec,pixel,CASE WHEN pixel={p} THEN member_key END AS member_key
                      FROM {parquet(files)} WHERE pixel IN {region}""").fetchdf()
    inside=points.pixel.eq(p).to_numpy()
    all_pos=coordinates(points.ra,points.dec)
    core=all_pos[inside]
    limit=2*np.sin(np.deg2rad(.7/3600)/2)
    near=cKDTree(all_pos).query(core,k=2,distance_upper_bound=limit,workers=2)[0][:,1]<=limit
    old_near=np.zeros(len(core),dtype=bool)
    if old:
        prior=db.sql(f"SELECT ra,dec FROM {parquet(old)} WHERE pixel IN {region}").fetchdf()
        if len(prior):
            old_near=cKDTree(coordinates(prior.ra,prior.dec)).query(core,distance_upper_bound=limit,workers=2)[0]<=limit
    flags=pa.table(dict(member_key=pa.array(points.loc[inside,"member_key"].to_numpy(),pa.string()),
                        old_near=old_near,new_near=near))
    pq.write_table(flags.filter(pa.array(old_near|near)),temp/"part.parquet",compression="zstd")
    return dict(count=len(core),old_near=int(old_near.sum()),new_near=int(near.sum()))


def flags(db,root,key,temp):
    pos=parquet(sorted((root/"sky").glob("*/part.parquet")))
    det=parquet(sorted((root/"shared").glob("*/part.parquet")))
    copy(db,f"""SELECT *,substring(member_key,1,2) AS mb FROM (
                 SELECT member_key,old_near,new_near,false AS competing_member FROM {pos}
                 UNION ALL SELECT member_key,false,false,true FROM {det}) r""",temp/"parts","mb")
    return {}


def final(db,root,key,temp):
    src=parquet([root/"canonical"/key/"part.parquet"])
    f=sorted((root/"flags/all/parts").glob("mb="+key+"/*.parquet"))
    if f:
        db.execute(f"""CREATE TEMP TABLE marked AS SELECT member_key,bool_or(old_near) AS old_near,
                     bool_or(new_near) AS new_near,bool_or(competing_member) AS competing_member
                     FROM {parquet(f)} GROUP BY member_key""")
    else:
        db.execute("CREATE TEMP TABLE marked(member_key VARCHAR,old_near BOOLEAN,new_near BOOLEAN,competing_member BOOLEAN)")
    dest=temp/"part.parquet"
    copy(db,f"""SELECT c.*,coalesce(m.old_near,false) AS old_near,coalesce(m.new_near,false) AS new_near,
              coalesce(m.competing_member,false) AS competing_member,
              m.member_key IS NULL AND NOT state_conflict AS unique_identity,
              mode='joint_multi_epoch' AND span>=5 AND greatest(se_e,se_n)<=10
                  AND NOT list_contains(flags,'large_residual') AND NOT list_contains(flags,'single_tt_day') AS long_joint
              FROM {src} c LEFT JOIN marked m USING(member_key)""",dest)
    modes=db.execute("""SELECT mode,count(*) AS candidates,sum(unique_identity::INT) AS closed,
                 sum((unique_identity AND long_joint)::INT) AS long_joint,sum(old_near::INT) AS old_positional_competition,
                 sum(new_near::INT) AS new_positional_competition,sum(competing_member::INT) AS shared_detection,
                 sum(state_conflict::INT) AS inconsistent_same_members FROM read_parquet(?) GROUP BY mode""",
                 [str(dest)]).fetchdf().to_dict("records")
    return dict(modes=modes)


STAGES=dict(canonical=canonical,indices=indices,shared=shared,baseline=baseline,sky=sky,flags=flags,final=final)


def process_stage(root,name,tasks,binding,workers):
    print("OWNERS",name,"BEGIN",len(tasks),flush=True)
    jobs=[(root,name,key,binding,args) for key,args in tasks]
    if workers==1:
        recs=[stage(j) for j in jobs]
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            recs=list(pool.map(stage,jobs))
    mark={key:signature(r) for (key,_),r in zip(tasks,recs)}
    check=root/(name+".json")
    data=dict(stage=name,input=binding,entries=mark)
    if check.is_file() and read(check)!=data:
        raise ValueError("Changed completed ownership stage")
    save_json(check,data)
    print("OWNERS",name,"DONE",len(tasks),flush=True)
    return signature(data),recs


def run(base,scope="all-owners",workers=10):
    work=base/"v2.6"
    old=base/"v2.4/joint"
    root=work/("wide-owners" if scope=="all-owners" else "wide-owners-pilot")
    raw=read(root/"input.json")
    plan=old/"registration/private_full_coordinate_plan.json"
    if raw["plan"]!=digest(plan) or digest(old/"catalogue/v22_catalogue_ownership_summary.json")!=CLOSURE or raw["duckdb"]!=duckdb.__version__:
        raise ValueError("Changed footprint, baseline or partition hash engine")
    entries=read(plan)["cores"]
    if scope!="all-owners":
        entries=[entries[i] for i in np.linspace(0,len(entries)-1,8,dtype=int)]
    # The signed raw source and both supplementary row counts were checked at
    # intake. Verify every staged parquet before using it in the global closure.
    for key,sig in raw["parts"].items():
        part=root/"input"/key
        rec=read(part/"receipt.json")
        if signature(rec)!=sig or checked(part,rec["ticket"])!=rec:
            raise ValueError("Incomplete staged footprint")
    pre=sorted({p.name[3:] for p in (root/"input").glob("???/data/mb=*")})
    ready,recs=process_stage(root,"canonical",[(p,()) for p in pre],signature(raw),workers)
    rows=sum(r["count"] for r in recs)
    if sum(r["input_rows"] for r in recs)!=raw["raw_rows"]["finite_candidate"]:
        raise ValueError("Canonical count differs from signed finite inputs")
    grouped=[pre[i:i+16] for i in range(0,len(pre),16)]
    index,_=process_stage(root,"indices",[(f"{i:03d}",(ps,)) for i,ps in enumerate(grouped)],ready,min(4,workers))
    buckets=sorted({p.name[7:] for p in (root/"indices").glob("???/members/bucket=*")})
    shared_key,_=process_stage(root,"shared",[(b,()) for b in buckets],index,workers)
    with database(Path(os.environ["TMPDIR"])/"pixel-inventory") as db:
        files=sorted((root/"canonical").glob("*/part.parquet"))
        pix=[r[0] for r in db.sql("SELECT DISTINCT pixel FROM "+parquet(files)+" ORDER BY pixel").fetchall()]
    base_key,_=process_stage(root,"baseline",[("m0",(old/"catalogue/catalogue.duckdb",pix))],index,1)
    sky_key,regions=process_stage(root,"sky",[(str(p),()) for p in pix],base_key,workers)
    if sum(r["count"] for r in regions)!=rows:
        raise ValueError("HEALPix ownership did not cover every canonical source")
    flag_key,_=process_stage(root,"flags",[("all",())],signature([shared_key,sky_key]),1)
    final_key,parts=process_stage(root,"final",[(p,()) for p in pre],flag_key,workers)
    modes={}
    for part in parts:
        for r in part["modes"]:
            modes.setdefault(r["mode"],Counter()).update({k:int(v) for k,v in r.items() if k!="mode"})
    if sum(r["candidates"] for r in modes.values())!=rows:
        raise ValueError("Final states did not conserve canonical physical members")
    publish(work,root,scope,entries,raw,final_key,parts,pre,modes)


def publish(work,root,scope,entries,raw,final_key,parts,pre,modes):
    dest=work/"closure"/scope
    dest.mkdir(exist_ok=True,parents=True)
    catalog=dest/"physical.duckdb"
    mark=dest/"receipt.json"
    if mark.exists():
        done=read(mark)
        if done.get("part_manifest")!=final_key or digest(catalog)!=done["catalogue_sha256"]:
            raise ValueError("Changed published ownership receipt")
        return
    files=[str(work/d/(e["core"]+".parquet")) for e in entries for d in ("incremental","boundary")]
    final_files=[root/"final"/p/"part.parquet" for p in pre]
    path=dest/("wide-"+os.environ["SLURM_JOB_ID"]+".duckdb")
    with duckdb.connect(str(path)) as db:
        db.execute("SET threads=8")
        db.read_parquet(files,filename=True,union_by_name=True).create_view("inputs",replace=True)
        db.execute("CREATE OR REPLACE VIEW wide_rows AS SELECT * FROM "+parquet(final_files))
        db.execute("""CREATE OR REPLACE VIEW new_states AS SELECT member_key,ra,dec,mode,epoch,pm_e,pm_n,
                se_e,se_n,span,flags,graph,nsc_shape,filename,copies,pixel,competing_member,old_near,new_near,
                unique_identity,long_joint,state_conflict FROM wide_rows""")
        db.execute("CREATE OR REPLACE VIEW incremental_solutions AS SELECT * FROM wide_rows WHERE unique_identity")
        db.execute("CREATE OR REPLACE TABLE signed_parts(path VARCHAR,sha256 VARCHAR)")
        db.executemany("INSERT INTO signed_parts VALUES (?,?)",[(str(f),r["files"]["part.parquet"]) for f,r in zip(final_files,parts)])
        if db.sql("SELECT count(*) FROM incremental_solutions").fetchone()[0]!=sum(r["closed"] for r in modes.values()):
            raise ValueError("Published finite ground view disagrees with owner partition accounting")
    path.replace(catalog)
    summary=dict(sample=scope.split("-")[0],origins=len(entries),boundary_supplement=True,
                 baseline=CLOSURE,states=raw["raw_rows"],modes=[dict(mode=k,**v) for k,v in sorted(modes.items())],
                 implementation=digest(Path(__file__)),catalogue_sha256=digest(catalog),part_manifest=final_key,
                 raw_manifest=signature(raw),bound_partitions=len(final_files),
                 scope="Complete physical-member and shared-detection comparisons. Exact spherical neighbours within 0.7 arcsec at J2015.5, including all adjacent cells. All inconsistent identical-member PM or reference claims are flagged and excluded from unique ground states.")
    save_json(mark,summary)
    save_json(work/("public/v26_closed_"+scope+"_summary.json"),summary)


def compare_catalogues(old,new):
    # DuckDB 1.1 resolves nested persistent views in the current catalogue.
    # Read each product through its native connection before comparing every row.
    from tempfile import TemporaryDirectory
    with TemporaryDirectory(dir=os.environ["TMPDIR"]) as scratch, duckdb.connect() as comparison:
        counts={}
        for table in ("new_states","incremental_solutions"):
            fields=None
            files=[]
            for label,path in (("original",old),("bounded",new)):
                dest=Path(scratch)/(label+"-"+table+".parquet")
                with duckdb.connect(str(path),read_only=True) as source:
                    if fields is None:
                        cols=[r[0] for r in source.sql("DESCRIBE "+table).fetchall()]
                        fields=",".join('"'+c+'"' for c in cols)
                    copy(source,f"SELECT {fields} FROM {table}",dest)
                files.append(parquet([dest]))
            for a,b in (files,files[::-1]):
                difference=comparison.sql(f"SELECT count(*) FROM (SELECT * FROM {a} EXCEPT ALL SELECT * FROM {b})").fetchone()[0]
                if difference:
                    raise ValueError(f"Changed {difference} ordinary scientific rows in {table}")
            counts[table]=comparison.sql("SELECT count(*) FROM "+files[1]).fetchone()[0]
    return counts


def validate_ordinary(base,workers):
    work=base/"v2.6"
    plan=base/"v2.4/joint/registration/private_full_coordinate_plan.json"
    entries=read(plan)["cores"]
    entries=[entries[i] for i in np.linspace(0,len(entries)-1,8,dtype=int)]
    binding=digest(plan)
    r=inputs_task((work,"000",entries,binding,"wide-owners-pilot"))
    save_json(work/"wide-owners-pilot/input.json",dict(plan=binding,baseline=CLOSURE,
              raw_rows=r["states"],duckdb=duckdb.__version__,parts={"000":signature(r)}))
    run(base,"ordinary-wide-owners",workers)
    old=work/"closure/ordinary-owners"
    new=work/"closure/ordinary-wide-owners"
    prev=read(old/"receipt.json")
    if digest(old/"physical.duckdb")!=prev["catalogue_sha256"]:
        raise ValueError("Changed original eight-origin pilot")
    counts=compare_catalogues(old/"physical.duckdb",new/"physical.duckdb")
    save_json(work/"public/v26_bounded_owner_parity_summary.json",dict(
            origins=len(entries),counts=counts,original=prev["catalogue_sha256"],
            wide=read(new/"receipt.json")["catalogue_sha256"],
            comparison="Both directions of EXCEPT ALL on every original column, including members, motion, full covariance, weights, ownership and collisions."))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers",type=int,default=10)
    p.add_argument("--pilot-first",action="store_true")
    p.add_argument("--resume-intake",action="store_true",help="Complete and verify signed origin partitions in this allocation")
    args=p.parse_args()
    if not os.getenv("SLURM_JOB_ID") or not 1<=args.workers<=int(os.environ["SLURM_CPUS_PER_TASK"]):
        p.error("Use a Slurm CPU allocation")
    base=Path(os.environ["PSCRATCH"])/"deep-proper-motion"
    if args.resume_intake:
        from .wide_ownership_input_v26 import run as stage_inputs
        stage_inputs(base)
    if args.pilot_first:
        validate_ordinary(base,min(args.workers,6))
    run(base,workers=args.workers)
