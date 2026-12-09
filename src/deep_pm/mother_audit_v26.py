"""Account for every native input identity and finite ground state after closure."""
import argparse
import os
from pathlib import Path

from .io import digest, save_json
from .mother_catalogue_v26 import open_inventory
from .reference_visits_v26 import read


def run(base, scope):
    work = base / "v2.6"
    identity = work / "identity" / scope / "receipt.json"
    closure = work / "closure" / scope / "receipt.json"
    inventory = base / "v2.5/public/v25_mother_inventory_states_summary.json"
    previous = read(inventory)
    ground = read(closure)
    native = {}
    with open_inventory(base,scope) as db:
        db.execute("SET threads=12")
        db.execute("SET memory_limit='54GB'")
        db.execute("SET temp_directory=?", [os.environ["TMPDIR"]])
        for table,key in (("nsc","id"),("xiao","index_xiao")):
            totals = db.sql(f"""SELECT solution_state,count(*) AS n,count(physical_id) AS linked
                           FROM {table}_input GROUP BY solution_state""").fetchall()
            parent = previous["catalogues"][table]["parent"]
            if sum(n for _,n,_ in totals)!=parent:
                raise ValueError(f"{table} input ledger did not conserve its parent")
            for state,n,linked in totals:
                expected = n if state in ("frozen_exact","increment_exact") else 0
                if linked!=expected:
                    raise ValueError(f"{table} common identity disagrees with {state}")
            # Native archives are allowed to overlap each other. Count physical
            # states only in the independently owned ground view below.
            native[table]=dict(parent=parent, key=key, states={s:n for s,n,_ in totals})
        states=db.sql("""select solution_provenance,mode,count(*),sum(recommended_long_joint::int)
                       from ground group by all order by 1,2""").fetchall()
        expected_n = 85860706 + sum(int(mode["closed"]) for mode in ground["modes"])
        if sum(n for _,_,n,_ in states)!=expected_n:
            raise ValueError("Ground states and the signed owner table disagree")
        unresolved=dict(db.sql("select status,count(*) from candidate_ledger group by status").fetchall())
        deferred=dict(db.sql("""select final_disposition,count(*) from candidate_ledger
                             where status='cross_owner_deferred' group by final_disposition""").fetchall())
        expected_unresolved={s:n for s,n in ground["states"].items() if s!="finite_candidate"}
        if unresolved!=expected_unresolved:
            raise ValueError("Missing candidate or competing assignment")
    save_json(work / ("public/v26_mother_audit_"+scope.replace("-","_")+"_summary.json"),dict(
              native=native,ground=[dict(provenance=p,mode=m,n=n,long_joint=q) for p,m,n,q in states],
              input_exit_rows=unresolved,final_boundary_disposition=deferred,closure_sha256=digest(closure),
              identity_sha256=digest(identity),native_inventory_sha256=digest(inventory),
              meaning="Ground counts refer to unique fitted physical identities. Native inventory counts are catalogue-specific, can overlap, and include externally published PM. Unfitted candidates can recur in more than one origin and are reported as rows."))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("scope",choices=["all-owners","ordinary"])
    if not os.getenv("SLURM_JOB_ID"):
        p.error("Use Slurm")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion",p.parse_args().scope)
