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


def build(base):
    old=base/"v2.4/joint"
    work=base/"v2.7"
    output=work/"adopted/graph"
    output.mkdir(parents=True,exist_ok=True)
    decision=work/"decision.json"
    policy=read(decision)
    if policy["reference"]!="native_flags" or not policy["whole_component_budget_verified"]:
        raise ValueError("This builder requires the adopted native-flag model and its full-component budget")
    audit=work/"public/v27_full_reference_amendment_summary.json"
    costs=work/"public/v27_replay_cost_and_parity_summary.json"
    if digest(audit)!=policy["amendment_sha256"] or digest(costs)!=policy["cost_sha256"]:
        raise ValueError("Adopted decision and complete measurements differ")
    before_path=old/"graph/v22_global_graph_summary.json"
    before=read(before_path)
    ticket=dict(graph=digest(before_path),decision=digest(decision),code=digest(Path(__file__)))
    proof=output/"v22_global_graph_summary.json"
    if proof.exists():
        if read(proof)["ticket"]!=ticket:
            raise ValueError("Incompatible adopted graph")
        return
    with duckdb.connect(str(output/"reference.duckdb")) as db:
        db.execute("SET threads=24")
        db.execute("SET memory_limit='150GB'")
        db.execute("SET preserve_insertion_order=false")
        db.execute("SET temp_directory=?",[os.environ["TMPDIR"]])
        db.execute("ATTACH "+literal(old/"graph/reference.duckdb")+" AS prior (READ_ONLY)")
        db.execute("CREATE OR REPLACE TEMP VIEW bad AS SELECT DISTINCT detection_id FROM read_parquet("+literal(work/"reference-flags/*.parquet")+")")
        # Never introduce a measurement by deleting data from a peeled graph.
        db.execute("CREATE OR REPLACE TABLE active AS SELECT a.* FROM prior.active a ANTI JOIN bad b USING(detection_id)")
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
    build(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
