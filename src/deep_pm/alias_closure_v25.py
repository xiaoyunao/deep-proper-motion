"""Close the registered NSC inventory and exact v2.4-to-NSC identity incidences."""
import argparse
import json
import os
from pathlib import Path

import duckdb

from .io import digest, save_json
from .paper_readout_v25 import BASELINE, CLOSURE


def literal(value):
    return "'"+str(value).replace("'","''")+"'"


def signed_tables(entries, base, filename, value_key):
    paths=[]
    for entry in entries:
        folder=base/entry["core"]
        path=folder/filename
        receipt=json.loads((folder/"receipt.json").read_text())
        if digest(path)!=receipt[value_key]:
            raise ValueError("Changed signed candidate inventory")
        ticket=receipt.get("binding",receipt.get("ticket",{}))
        if ticket["registration" if "registration" in ticket else "source"]!=entry["source_receipt_sha256"]:
            raise ValueError("Changed origin input across census")
        paths.append(path)
    return "["+",".join(literal(p) for p in paths)+"]"


def run(base, work, with_links):
    root=base/"joint"
    closing=root/"catalogue/v22_catalogue_ownership_summary.json"
    if digest(closing)!=CLOSURE:raise ValueError("Wrong source closure")
    plan=root/"registration/private_full_coordinate_plan.json"
    plan_hash=digest(plan)
    proof=json.loads((root/"catalogue/private_closure_binding.json").read_text())
    if proof["plan_sha256"]!=plan_hash:raise ValueError("Changed source plan")
    entries=json.loads(plan.read_text())["cores"]
    previous=work/"public/v25_alias_closure_summary.json"
    result_path=work/"public"/("v25_alias_link_closure_summary.json" if with_links else previous.name)
    if result_path.exists():
        raise ValueError("Signed closure already published")
    if with_links:
        prior=json.loads(previous.read_text())
        if prior["closure_sha256"]!=CLOSURE or prior["registration_sha256"]!=plan_hash:
            raise ValueError("Different alias closure")
    else:
        cores=signed_tables(entries,work/"aliases","private_nsc_aliases.parquet","sha256")
    shape=literal(root/"native-area/private_supported_points_40.parquet")
    output=work/"private_alias_closure"
    output.mkdir(exist_ok=True)
    with duckdb.connect(str(output/"private_alias_inventory.duckdb")) as db:
        db.execute("set threads=?", [min(8,int(os.environ["SLURM_CPUS_PER_TASK"]))])
        db.execute("set memory_limit='24GB'")
        db.execute("set temp_directory=?",[str(output/"spill")])
        if with_links:
            totals={key: prior[key] for key in ("owned_rows","common_reference_rows","supported_unique_alias",
                                                 "supported_unique_finite_nsc","duplicate_alias_ids","duplicate_alias_rows")}
            number=db.execute("SELECT count(*) FROM supported").fetchone()[0]
            if number!=totals["supported_unique_alias"]+totals["duplicate_alias_rows"]:
                raise ValueError("Changed closed alias table")
        else:
            # Only the half-open native owner claims each alias position. Applying
            # the same geometry as the Xiao marginal census makes scope explicit.
            db.execute(f"""CREATE OR REPLACE TABLE owned AS
                 SELECT id, ra, dec, official_has_finite_pm,
                        ((least(7199,floor((dec+90)*40)::integer)//40*360+floor(ra%360*40)::integer//40)*1600
                        + least(7199,floor((dec+90)*40)::integer)%40*40
                        + floor(ra%360*40)::integer%40) pid
                 FROM read_parquet({cores}) WHERE in_core""")
            db.execute(f"""CREATE OR REPLACE TABLE opportunities AS
                     SELECT o.* FROM owned o SEMI JOIN read_parquet({shape}) p USING(pid) WHERE true""")
            db.execute(f"""CREATE OR REPLACE TABLE supported AS
                       SELECT o.* FROM opportunities o SEMI JOIN
                       (SELECT pid FROM read_parquet({shape}) WHERE ok) p USING(pid)""")
            # Repeated same object IDs with distinct owners are rare but remain
            # unadmitted. No arbitrary row is picked to resolve competing states.
            db.execute("""CREATE OR REPLACE TABLE duplicate_ids AS
                   SELECT id,count(*) alias_rows FROM supported GROUP BY id HAVING count(*)>1""")
            totals=dict(owned_rows=db.execute("SELECT count(*) FROM owned").fetchone()[0],
                        common_reference_rows=db.execute("SELECT count(*) FROM opportunities").fetchone()[0])
            n=db.execute("""SELECT count(*),count(*) FILTER(WHERE official_has_finite_pm)
                               FROM supported ANTI JOIN duplicate_ids USING(id)""").fetchone()
            duplicates=db.execute("SELECT count(*),coalesce(sum(alias_rows),0) FROM duplicate_ids").fetchone()
            totals.update(supported_unique_alias=n[0],supported_unique_finite_nsc=n[1],
                          duplicate_alias_ids=duplicates[0],duplicate_alias_rows=duplicates[1])
            if sum(n[:1])+duplicates[1]!=db.execute("SELECT count(*) FROM supported").fetchone()[0]:
                raise ValueError("NSC archive identity count did not close")
        if with_links:
            paths=signed_tables(entries,work/"member_links","private_links.parquet","digest")
            db.execute(f"""CREATE OR REPLACE TABLE nsc_links AS
                SELECT src,alias,measurements FROM read_parquet({paths}) WHERE survey='NSC'""")
            db.execute("""CREATE OR REPLACE TABLE exact_links AS
               SELECT l.src,l.alias FROM nsc_links l
               SEMI JOIN (SELECT src FROM nsc_links GROUP BY src HAVING count(*)=1) s USING(src)
               SEMI JOIN (SELECT alias FROM nsc_links GROUP BY alias HAVING count(*)=1) a USING(alias)
               SEMI JOIN (SELECT id alias FROM supported ANTI JOIN duplicate_ids USING(id)) e USING(alias)""")
            totals.update(secure_one_to_one_nsc_baseline=db.execute("SELECT count(*) FROM exact_links").fetchone()[0],
                          all_nsc_alias_links=db.execute("SELECT count(*) FROM nsc_links").fetchone()[0])
        db.execute("checkpoint")
    save_json(result_path,
        dict(baseline=BASELINE,closure_sha256=CLOSURE,registration_sha256=plan_hash,registered_cores=len(entries),
             **totals,slurm_job=os.environ["SLURM_JOB_ID"],
             scope="Owner-position catalogue aliases unselected by morphology. Shared native reference/time cells sampled at .025 degree. Exact links require one physical v2.4 object and one NSC alias. Other alias records remain candidates for physical identity resolution."))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("base",type=Path);p.add_argument("output",type=Path);p.add_argument("--with-links",action="store_true")
    a=p.parse_args()
    if not os.getenv("SLURM_JOB_ID"):
        p.error("Use a Slurm allocation")
    run(a.base,a.output,a.with_links)
