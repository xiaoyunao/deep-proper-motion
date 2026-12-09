"""Close source and detection identities for morphology-neutral M0 candidates."""
import argparse
from pathlib import Path
import os

import duckdb
import healpy as hp
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from .exposure_catalogues import coordinates
from .io import digest, save_json
from .paper_readout_v25 import CLOSURE
from .reference_visits_v26 import read


def run(base,sample,include_boundaries=False,registered=None):
    work=base/"v2.6"
    root=base/"v2.4/joint"
    if digest(root/"catalogue/v22_catalogue_ownership_summary.json")!=CLOSURE:
        raise ValueError("Changed M0")
    entries=read(root/"registration/private_full_coordinate_plan.json")["cores"]
    if registered is not None:
        if sample!="gps-ordinary" or not registered:
            raise ValueError("Expected frozen ordinary GPS1+ coverage")
        entries=[e for e in entries if e["core"] in registered]
        if len(entries)!=len(registered):
            raise ValueError("Unknown ordinary validation origin")
    elif sample=="s82":
        known={p.stem for p in (base/"v2.5/private_s82_exit").glob("*.parquet")}
        entries=[e for e in entries if e["core"] in known]
        if len(entries)!=397:
            raise ValueError("Changed S82 registry")
    elif sample=="ordinary":
        entries=[entries[i] for i in np.linspace(0,len(entries)-1,8,dtype=int)]
    label = sample + "-owners" if include_boundaries else sample
    out=work/"closure"/label
    out.mkdir(exist_ok=True,parents=True)
    files=[]
    source=work/"incremental"
    for entry in entries:
        p=source/(entry["core"]+".parquet")
        proof=read(p.with_suffix(".json"))
        if digest(p)!=proof["sha256"] or proof["ticket"]["input"]!=entry["source_receipt_sha256"]:
            raise ValueError("Changed candidate partition")
        files.append(str(p))
        if include_boundaries:
            boundary = work / "boundary" / p.name
            marker = read(boundary.with_suffix(".json"))
            if (marker["ticket"]["candidates"] != proof["sha256"] or
                    marker["deferred"] != proof["counts"].get("cross_owner_deferred", 0) or
                    digest(boundary) != marker["sha256"]):
                raise ValueError("Deferred ledger and ownership supplement disagree")
            files.append(str(boundary))
    model=digest(Path(__file__))
    catalog=out/"physical.duckdb"
    done=out/"receipt.json"
    if done.exists():
        valid={model, "a055569a402cb1ffcf616a02de67e71fb485afa01a2bec7643a66993b0cd387f"}
        if not include_boundaries and registered is None and not read(done).get("boundary_supplement", False):
            valid.add("e435c964cd94a459ad55b3d2023c842ef0000c19b78c75fb3dcfd182725450ae")
        if registered is None:
            # Before the optional GPS1+ origin selection was introduced, these
            # registered scopes used identical closure and ownership rules.
            valid.add("03bd21f7795f1f86ba8f4aa08dbd8a1748eb834d29e5b3e873d3d280e6c33756")
        receipt=read(done)
        if registered is not None and receipt.get("registered")!=sorted(registered):
            raise ValueError("Changed GPS1+ origin registration")
        if receipt["implementation"] not in valid or digest(catalog)!=receipt["catalogue_sha256"]:
            raise ValueError("Inconsistent closed catalogue")
        return
    scratch=out/("physical-"+os.environ["SLURM_JOB_ID"]+".duckdb")
    with duckdb.connect(str(scratch)) as db:
        db.execute("SET threads="+os.environ["SLURM_CPUS_PER_TASK"])
        # Keep memory for Arrow, the spherical neighbour trees and the filesystem.
        memory_gb = 8
        if sample == "all" and os.getenv("SLURM_MEM_PER_NODE"):
            memory_gb = max(1, min(120, int(os.environ["SLURM_MEM_PER_NODE"]) // 2048))
        db.execute(f"SET memory_limit='{memory_gb}GB'")
        db.execute(f"SET temp_directory='{os.environ['TMPDIR']}/closure'")
        db.execute(f"ATTACH '{root}/catalogue/catalogue.duckdb' AS frozen (READ_ONLY)")
        # Signed parquet files remain the primary per-candidate data product.
        # Retain non-finite states in the input ledger without conflating them
        # with measured PM. The same identity can be loaded by adjacent origins.
        db.read_parquet(files,filename=True,union_by_name=True).create_view("inputs")
        db.execute("""CREATE TABLE finite AS SELECT member_key, ra,dec,mode,epoch,pm_e,pm_n,se_e,se_n,span,
          flags,graph,nsc_shape,filename, count(*) over(partition by member_key) copies FROM inputs
          WHERE status='finite_candidate' QUALIFY row_number() over(partition by member_key order by filename)=1""")
        if db.sql("""select count(*) from (select member_key from inputs where status='finite_candidate'
            group by member_key having max(pm_e)-min(pm_e)>1e-5 or max(pm_n)-min(pm_n)>1e-5 or count(distinct graph)>1)""").fetchone()[0]:
            raise ValueError("Identical physical members have inconsistent states")
        if db.sql("select count(*) from finite where epoch!=2015.5 or not isfinite(pm_e+pm_n+ra+dec) or not (se_e>0 and se_n>0)").fetchone()[0]:
            raise ValueError("Invalid source state")
        db.execute("""CREATE TABLE competing_member AS WITH expanded AS
             (SELECT i.member_key,unnest(i.ids) AS id FROM inputs i JOIN finite f USING (member_key,filename)
             WHERE i.status='finite_candidate'), conflict AS (select id from expanded group by id having count(*)>1)
             select distinct member_key from expanded semi join conflict using(id)""")
        db.execute("CREATE TABLE cells(member_key VARCHAR, pixel INTEGER)")
        # Using two connections avoids invalidating the active arrow cursor.
        con=db.cursor()
        reader=con.execute("select member_key,ra,dec from finite").fetch_record_batch(150000)
        for batch in reader:
            d=batch.to_pandas()
            chunk=pd.DataFrame({"member_key":d.member_key,"pixel":hp.ang2pix(16,d.ra.to_numpy(),d.dec.to_numpy(),lonlat=True,nest=True)})
            db.register("chunk",chunk)
            db.execute("insert into cells select * from chunk")
            db.unregister("chunk")
        con.close()
        db.execute("CREATE TABLE adjacent_source(member_key VARCHAR PRIMARY KEY,old_near BOOLEAN,new_near BOOLEAN)")
        db.execute("CREATE TABLE sorted_sources AS SELECT f.member_key,f.ra,f.dec,c.pixel FROM finite f JOIN cells c USING(member_key) ORDER BY pixel")
        # Native M0 pixels are RING NSIDE128; map exact children of each nested
        # NSIDE16 neighbour to the corresponding NSIDE128 RING indices.
        threshold=2*np.sin(np.deg2rad(.7/3600)/2)
        central=[r[0] for r in db.sql("select distinct pixel from cells order by pixel").fetchall()]
        needed=set(central)
        for cell in central:
            needed.update(int(p) for p in hp.get_all_neighbours(16,cell,nest=True) if p>=0)
        parents=np.array(sorted(needed),dtype=int)
        child=(parents[:,None]*64+np.arange(64)).ravel()
        mapping=pd.DataFrame({"pixel":np.repeat(parents,64),"pixel128":hp.nest2ring(128,child)})
        db.register("mapping",mapping)
        db.execute("create temp table baseline as select ra_deg,dec_deg,pixel from frozen.accepted join mapping using(pixel128) order by pixel")
        for cell in central:
            around=hp.get_all_neighbours(16,cell,nest=True)
            pix=np.r_[cell,around[around>=0]]
            ranges=",".join(map(str,pix.tolist()))
            new=db.sql(f"select * from sorted_sources where pixel in ({ranges})").fetchdf()
            old=db.sql(f"select ra_deg,dec_deg from baseline where pixel in ({ranges})").fetchdf()
            inside=new.pixel.eq(cell)
            xyz=coordinates(new.ra,new.dec)
            old_near=np.zeros(inside.sum(),bool)
            if len(old):
                old_near=cKDTree(coordinates(old.ra_deg,old.dec_deg)).query(xyz[inside],distance_upper_bound=threshold)[0]<=threshold
            near=cKDTree(xyz).query(xyz[inside],k=2,distance_upper_bound=threshold)[0][:,1]<=threshold
            local=pd.DataFrame({"member_key":new.loc[inside,"member_key"],"old_near":old_near,"new_near":near})
            db.register("local",local)
            db.execute("insert into adjacent_source select * from local")
            db.unregister("local")
        db.execute("""create table new_states as select f.*,c.pixel,coalesce(m.member_key is not null,false) competing_member,
             a.old_near,a.new_near,not(a.old_near or a.new_near or m.member_key is not null) unique_identity,
             (mode='joint_multi_epoch' and span>=5 and greatest(se_e,se_n)<=10 and
             not list_contains(flags,'large_residual') and not list_contains(flags,'single_tt_day')) long_joint
             from finite f join cells c using(member_key) join adjacent_source a using(member_key)
             left join competing_member m using(member_key)""")
        result=db.sql("""select mode,count(*) candidates,sum(unique_identity::integer) closed,
             sum((unique_identity and long_joint)::integer) long_joint,sum(old_near::integer) old_positional_competition,
             sum(new_near::integer) new_positional_competition,sum(competing_member::integer) shared_detection
             from new_states group by mode""").fetchdf().to_dict("records")
        counts=dict(db.sql("select status,count(*) from inputs group by status").fetchall())
        # Store a portable private view path based on this persistent PScratch
        # namespace. Expose flags and true full covariance for every unique state.
        db.execute("""create view incremental_solutions as select i.*,s.long_joint,s.pixel
               from inputs i join new_states s using(member_key,filename)
               where i.status='finite_candidate' and s.unique_identity""")
        if db.sql("select count(*) from incremental_solutions").fetchone()[0]!=sum(r["closed"] for r in result):
            raise ValueError("Physical and fitted source counts disagree")
        db.execute("detach frozen")
    scratch.replace(catalog)
    summary=dict(sample=sample,origins=len(entries),boundary_supplement=include_boundaries,baseline=CLOSURE,states=counts,modes=result,
           scope="Same-member copies collapsed. All competing new claims, 0.7 arcsec J2015.5 ground neighbours or uncertain boundary states have explicit status. Long-joint quality is shape-neutral; scientifically validated recovery needs independent positions.",
           implementation=model,catalogue_sha256=digest(catalog))
    if registered is not None:
        summary["registered"]=sorted(registered)
    save_json(done,summary)
    save_json(work/f"public/v26_closed_{label}_summary.json",{k:v for k,v in summary.items() if k!="registered"})


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("sample",choices=["ordinary","s82","all"])
    p.add_argument("--include-boundaries", action="store_true")
    a=p.parse_args()
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",a.sample,a.include_boundaries)
