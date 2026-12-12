"""Close competing, independently tested memberships behind a single staged master."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import os

import duckdb
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.stats import chi2

from .alias_closure_v25 import literal
from .io import read_summary,save_json,digest
from .production_targets_v27 import SCHEMA
from .motion_metadata_v28 import complete as metadata


def conflict_selection(offers):
    """Collapse exact duplicate proposals; no visit goes to competing high-confidence claims."""
    examples={}
    owners={}
    rejected=set()
    for row in offers:
        key=row["physical_id"]
        if key in examples:
            if set(row["ids"])!=set(examples[key]["ids"]):
                raise ValueError("Physical hash collision")
            previous=examples[key]
            if "lineage" in row and "lineage" in previous:
                previous["lineage"]=sorted(set(previous["lineage"])|set(row["lineage"]))
                if np.hypot(previous["pm_e"]-row["pm_e"],previous["pm_n"]-row["pm_n"])>1e-4:
                    raise ValueError("Equivalent members produce incompatible motions")
            continue
        examples[key]=row
        for identity in row["ids"]:
            if identity in owners and owners[identity]!=key:
                rejected.update([key,owners[identity]])
            else:
                owners[identity]=key
    return examples,rejected


def control_gate(outcomes,ok,inclusion=None):
    audit=[]
    keep=set()
    for flavor,group in outcomes.groupby(outcomes.route.eq("gaia_seed").map({True:"Gaia-assisted",False:"ground"})):
        group=group.loc[group.route.ne("gaia_holdout")]
        actual=ok.loc[ok.route.eq("gaia_seed") if flavor=="Gaia-assisted" else ok.route.ne("gaia_seed")]
        for lo,hi in ((50,100),(100,300),(300,1000),(1000,2000.0001)):
            candidate=actual.loc[actual.speed.ge(lo)&actual.speed.lt(hi)]
            n=candidate.physical_id.nunique()
            counts={}
            for label in ("shifted","incoherent"):
                controls=group.loc[group.trial.eq(label)&group.outcome.eq("control_pass")&group.speed.ge(lo)&group.speed.lt(hi)]
                counts[label]=controls.seed.nunique()
            probability=1/16 if inclusion is None else inclusion[flavor]
            if not 0<probability<=1:
                raise ValueError("Invalid control sampling probability")
            upper=(1/probability)*max(.5*chi2.ppf(.975,2*(k+1)) for k in counts.values())/n if n else None
            accepted=upper is not None and upper<=.01
            if accepted: keep.update(candidate.physical_id)
            audit.append(dict(route=flavor,speed_min=lo,candidates=n,controls=counts,inclusion=probability,
                  conditional_false_fraction_upper=None if upper is None else min(1.,float(upper)),adopt=accepted))
    return audit,keep


def install_roles(db,b,has_rows):
    if has_rows:
        for tag,path in [("large",b/"v2.7/main-production/graph/reference.duckdb"),
              ("small",b/"v2.7/reference-cost/graph/reference.duckdb"),("legacy",b/"v2.4/joint/graph/reference.duckdb")]:
            db.execute(f"ATTACH {literal(path)} AS {tag} (READ_ONLY)")
        db.execute("""CREATE OR REPLACE TABLE roles AS WITH training AS
            (SELECT detection_id,reference FROM large.active UNION ALL SELECT detection_id,reference FROM small.active),
            v AS (SELECT m.physical_id,t.reference,true AS train,list_contains(r.fit_ids,m.id) AS fit_used
               FROM adopted_members m JOIN rows r USING(physical_id) JOIN training t ON t.detection_id=m.id
               UNION ALL SELECT m.physical_id,h.reference,false,false FROM adopted_members m JOIN legacy.clean h
               ON h.detection_id=m.id ANTI JOIN (SELECT DISTINCT detection_id FROM read_parquet(?)) bad
               ON m.id=bad.detection_id WHERE h.is_holdout)
            SELECT physical_id,bool_or(train) AS training,bool_or(NOT train) AS held,bool_or(fit_used) AS shared,
            count(DISTINCT reference) AS n FROM v GROUP BY physical_id""",[str(b/"v2.7/reference-flags/*.parquet")])
    else:
        db.execute("CREATE OR REPLACE TABLE roles(physical_id VARCHAR,training BOOLEAN,held BOOLEAN,shared BOOLEAN,n BIGINT)")
    db.execute("""CREATE OR REPLACE TABLE additions AS SELECT -row_number() OVER (ORDER BY r.physical_id) AS key_id,
       r.* EXCLUDE(owner),coalesce(r.owner,r.origin) AS owner,
       CASE WHEN r.owner IS NULL THEN 'formal_position_outside_registered_footprint' WHEN r.owner<>r.origin
            THEN 'transferred_to_registered_core' ELSE 'registered_acquisition_core' END AS ownership_status,
       r.pm_e AS pmra,r.pm_n AS pmdec,coalesce(t.training,false) AS reference_used,coalesce(t.held,false) AS holdout_reference,
       coalesce(t.n,0) AS reference_count,CASE WHEN t.shared THEN 'conditional; shared reference self-inclusion cross covariance omitted'
            ELSE 'conditional; synchronized common reference covariance' END AS covariance_convention
       FROM rows r LEFT JOIN roles t USING(physical_id)""")


def run(b,parts=64,pilot=False):
    w=b/"v2.8"
    src=w/("motion-evidence-pilot" if pilot else "motion-evidence")
    out=w/("adoption-pilot" if pilot else "adoption")
    out.mkdir(exist_ok=True)
    trials=[]; offers=[]; binds={}
    for i in range(parts):
        base="%04d-of-%04d"%(i,parts)
        stage=src/"refits"
        r=read_summary(stage/(base+".json"))
        data=stage/(base+".parquet")
        ev=stage/(base+".evidence.parquet")
        if digest(data)!=r["output"] or digest(ev)!=r["evidence"]:
            raise ValueError("Changed refit or control ledger")
        binds[base]=r
        trials.append(pd.read_parquet(ev))
        offers.extend(pq.read_table(data).to_pylist())
    seal=dict(shards=binds,master=digest(b/"v2.7/main-production/master_catalogue.json"),
              science_graph=digest(b/"v2.7/main-production/adopted_reference.json"),
              implementation=digest(Path(__file__)),eligibility=digest(src/"evidence_summary.json"))
    inputs=out/"private_inputs.json"
    if inputs.is_file() and read_summary(inputs)!=seal:
        raise ValueError("Staged closure inputs differ")
    save_json(inputs,seal)
    outcomes=pd.concat(trials,ignore_index=True)
    examples,overlap=conflict_selection(offers)
    ok=outcomes.loc[outcomes.outcome.eq("eligible_for_global_competition") & ~outcomes.physical_id.isin(overlap)].copy()
    # One trajectory-independent control opportunity per seed and trial type.
    # Scale Poisson counting uncertainty to the one-in-sixteen control design.
    audit,keep=control_gate(outcomes,ok)
    # Pilot catalogues are evidence-only. Full release always also requires matched source readback.
    selected=[examples[k] for k in sorted(keep)]
    db=duckdb.connect(str(out/"amendments.duckdb"))
    db.execute("SET threads=16")
    db.execute("SET memory_limit='60GB'")
    db.execute("SET temp_directory=?",[os.environ["TMPDIR"]])
    db.execute(f"ATTACH {literal(src/'evidence.duckdb')} AS evidence (READ_ONLY)")
    db.register("kept",pa.Table.from_pylist(selected,schema=SCHEMA))
    db.execute("CREATE OR REPLACE TABLE rows AS FROM kept")
    db.execute("""CREATE OR REPLACE TABLE adopted_members AS SELECT physical_id,unnest(ids) AS id FROM rows""")
    n,distinct=db.sql("SELECT count(*),count(DISTINCT id) FROM adopted_members").fetchone()
    if n!=distinct:
        raise ValueError("New source membership is not exclusive")
    db.execute("""CREATE OR REPLACE TABLE aliases AS SELECT DISTINCT o.physical_id AS previous_id,m.physical_id AS adopted_id
               FROM adopted_members m JOIN evidence.owners o USING(id)""")
    missing=db.sql("""WITH hits AS (SELECT o.physical_id,max(o.size) AS expected,count(*) AS found,
               count(DISTINCT m.physical_id) AS next_sources FROM adopted_members m JOIN evidence.owners o USING(id)
               GROUP BY o.physical_id) SELECT count(*) FROM hits WHERE expected<>found OR next_sources<>1""").fetchone()[0]
    if missing:
        raise ValueError("An accepted amendment loses some previous measurements")
    db.execute("""CREATE OR REPLACE TABLE member_origins AS SELECT DISTINCT m.physical_id,m.id,e.origin
               FROM adopted_members m JOIN evidence.edges e ON m.id=e.detection_id WHERE e.trial='actual'""")
    if selected:
        metadata(db,b,selected)
        db.unregister("kept")
        db.register("kept",pa.Table.from_pylist(selected,schema=SCHEMA))
        db.execute("CREATE OR REPLACE TABLE rows AS FROM kept")
    install_roles(db,b,bool(selected))
    nold=db.sql("SELECT count(*) FROM aliases").fetchone()[0]
    db.close()
    save_json(out/"assessment.json",dict(inputs=digest(inputs),routes=audit,unique_proposed=len(examples),
          overlapping_offers=len(overlap),adopted=len(selected),replaced=nold,
          scope="Control-based upper sensitivity at 1:16 sampling; does not include all real blends. Pilot is ineligible for release."))
    if not pilot:
        save_json(out/"staged.json",dict(parent_manifest=seal["master"],amendment_database=digest(out/"amendments.duckdb"),
            input_sha=digest(inputs),assessment=digest(out/"assessment.json"),pilot=False))


if __name__=="__main__":
    if not os.environ.get("SLURM_JOB_ID"): raise SystemExit("Use NERSC Slurm")
    p=ArgumentParser()
    p.add_argument("--pilot",action="store_true")
    p.add_argument("--parts",type=int,default=64)
    a=p.parse_args()
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",a.parts,a.pilot)

