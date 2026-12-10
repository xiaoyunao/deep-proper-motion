"""Re-peel the signed C0 training set after the adopted native-quality amendments."""
import os
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from .alias_closure_v25 import literal
from .io import digest,save_json
from .reference_visits_v26 import read


def build(base, calibration_only=False, prepare_main=False):
    old=base/"v2.4/joint"
    work=base/"v2.7"
    folder = "main-production" if prepare_main else "reference-cost" if calibration_only else "adopted"
    output=work/folder/"graph"
    output.mkdir(parents=True,exist_ok=True)
    decision=work/"decision.json"
    audit=work/"public/v27_full_reference_amendment_summary.json"
    costs=work/"public/v27_replay_cost_and_parity_summary.json"
    if prepare_main:
        selected = [0]
        binding = dict(amendment=digest(audit), scoped_components=selected)
    elif calibration_only:
        selected = [1, 2, 3]
        binding = dict(amendment=digest(audit), scoped_components=selected)
    else:
        policy=read(decision)
        if policy["reference"]!="native_flags" or not policy["whole_component_budget_verified"]:
            raise ValueError("This builder requires the adopted native-flag model and its full-component budget")
        if digest(audit)!=policy["amendment_sha256"] or digest(costs)!=policy["cost_sha256"]:
            raise ValueError("Adopted decision and complete measurements differ")
        selected = [0, 1, 2, 3]
        binding = dict(decision=digest(decision), scoped_components=selected)
    before_path=old/"graph/v22_global_graph_summary.json"
    before=read(before_path)
    ticket=dict(graph=digest(before_path),binding=binding,code=digest(Path(__file__)))
    proof=output/"v22_global_graph_summary.json"
    if proof.exists():
        if read(proof)["ticket"]!=ticket:
            raise ValueError("Incompatible adopted graph")
        return
    with duckdb.connect(str(output/"reference.duckdb")) as db:
        db.execute("SET threads="+os.environ.get("SLURM_CPUS_PER_TASK","8"))
        db.execute("SET memory_limit=?",["28GB" if calibration_only else "150GB"])
        db.execute("SET preserve_insertion_order=false")
        db.execute("SET temp_directory=?",[os.environ["TMPDIR"]])
        db.execute("ATTACH "+literal(old/"graph/reference.duckdb")+" AS prior (READ_ONLY)")
        db.execute("CREATE OR REPLACE TEMP VIEW bad AS SELECT DISTINCT detection_id FROM read_parquet("+literal(work/"reference-flags/*.parquet")+")")
        # Never introduce a measurement by deleting data from a peeled graph.
        db.execute("""CREATE OR REPLACE TABLE active AS SELECT a.* FROM prior.active a
                   SEMI JOIN (SELECT "group" FROM read_parquet(?) WHERE component IN (SELECT unnest(?))) s USING("group")
                   ANTI JOIN bad b USING(detection_id)""",[str(old/"graph/private_group_components.parquet"),selected])
        history=[]
        while True:
            db.execute('CREATE OR REPLACE TABLE active_pairs AS SELECT DISTINCT reference,"group" FROM active')
            db.execute('CREATE OR REPLACE TEMP TABLE supported AS SELECT "group" FROM active_pairs GROUP BY 1 HAVING count(*)>=10')
            db.execute('CREATE OR REPLACE TEMP TABLE retained AS SELECT reference FROM active_pairs SEMI JOIN supported USING("group") GROUP BY 1 HAVING count(*)>=2')
            n=db.sql("SELECT count(*) FROM active").fetchone()[0]
            ng=db.sql('SELECT count(*) FROM active_pairs ANTI JOIN supported USING("group")').fetchone()[0]
            nr=db.sql('SELECT count(*) FROM active_pairs ANTI JOIN retained USING(reference)').fetchone()[0]
            history.append(dict(measurements=n,low_group_pairs=ng,low_reference_pairs=nr))
            if not ng and not nr:
                break
            db.execute('CREATE OR REPLACE TABLE active AS SELECT a.* FROM active a SEMI JOIN supported USING("group") SEMI JOIN retained USING(reference)')
        group=db.sql('SELECT DISTINCT "group" FROM active_pairs ORDER BY 1').fetchdf()
        group["gid"]=np.arange(len(group))
        db.register("gids",group)
        edge=db.sql('''WITH pairs AS (SELECT reference,gid FROM active_pairs JOIN gids USING("group")),
             anchor AS (SELECT reference,min(gid) center FROM pairs GROUP BY reference)
             SELECT DISTINCT center,gid FROM pairs JOIN anchor USING(reference)''').fetchnumpy()
        _,labels=connected_components(coo_matrix((np.ones(len(edge["gid"]),dtype=np.int8),(edge["center"],edge["gid"])),
                        shape=(len(group),len(group))),directed=False)
        group["component"]=labels
        prior=pd.read_parquet(old/"graph/private_group_components.parquet",columns=["group","component"]).rename(columns={"component":"previous"})
        group=group.merge(prior,on="group",validate="one_to_one")
        if not group.groupby("component").previous.nunique().eq(1).all():
            raise ValueError("Deleting measurements unexpectedly joined old components")
        db.register("classified",group)
        db.execute("CREATE OR REPLACE TABLE group_map AS SELECT * FROM classified")
        group.to_parquet(output/"private_group_components.parquet",index=False)
        portions=db.sql('SELECT component,count(*) n,count(DISTINCT reference) nr FROM active JOIN group_map USING("group") GROUP BY 1').fetchdf().set_index("component")
        comps=[]
        for k,g in group.groupby("component"):
            old_id=int(g.previous.iloc[0])
            old_component=next(c for c in before["components"] if c["component"]==old_id)
            outside=not {"NSC","SDSS"}<=set(g["group"].str.split(":").str[0])
            # The old chart was checked on a superset. It remains valid here,
            # including any child component produced by removing constraints.
            comps.append(dict(old_component,component=int(k),previous_component=old_id,
                groups=len(g),measurements=int(portions.loc[k,"n"]),reference_sources=int(portions.loc[k,"nr"]),
                status="no_cross_survey_link" if outside else "ready"))
        db.execute("CHECKPOINT")
    save_json(proof,dict(ticket=ticket,components=comps,peeling=history,training_measurements=history[-1]["measurements"]))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    modes=parser.add_mutually_exclusive_group()
    modes.add_argument("--calibration-only",action="store_true")
    modes.add_argument("--prepare-main",action="store_true")
    args=parser.parse_args()
    base=Path(os.environ["PSCRATCH"])/"deep-proper-motion"
    build(base, args.calibration_only, args.prepare_main)
    if args.prepare_main:
        from .full_reference_graph import export_component
        from time import monotonic
        t=monotonic()
        root=base/"v2.7/main-production"
        graph=read(root/"graph/v22_global_graph_summary.json")
        for comp in graph["components"]:
            if comp["status"]=="ready":
                export_component(root,comp["component"],"146GB",48)
        save_json(base/"v2.7/public/v27_production_reference_input_summary.json",
                  dict(graph=digest(root/"graph/v22_global_graph_summary.json"),components=[
                      dict(component=c["component"],groups=c["groups"],measurements=c["measurements"],
                           references=c["reference_sources"],status=c["status"])
                      for c in graph["components"]],peeling=graph["peeling"], export_seconds=monotonic()-t))
    if args.calibration_only:
        from .full_reference_graph import export_component
        from .full_reference_run import solve
        root=base/"v2.7/reference-cost"
        graph=read(root/"graph/v22_global_graph_summary.json")
        receipts=[]
        for c in graph["components"]:
            if c["status"]=="ready":
                component=c["component"]
                export_component(root,component,"28GB",8)
                solve(root,component,8)
                path=root/f"reference/component-{component:04d}/v22_reference_component_summary.json"
                summary=read(path)
                receipts.append(dict(previous_component=c["previous_component"],component=component,
                                     groups=c["groups"],measurements=c["measurements"],
                                     references=c["reference_sources"], elapsed_seconds=summary["elapsed_seconds"],
                                     receipt=digest(path)))
        save_json(base/"v2.7/public/v27_small_component_rebuild_summary.json",
                  dict(graph=digest(root/"graph/v22_global_graph_summary.json"), solved=receipts,
                       peeling=graph["peeling"],
                       scope="Complete smaller physical components after native bad-flag removal. Private timing and numerical test only; never used as an adopted catalogue."))
