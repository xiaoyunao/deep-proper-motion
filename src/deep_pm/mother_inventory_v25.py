"""Close explicit input-identity states while preserving open physical matches."""
import argparse
import json
import os
from pathlib import Path

import duckdb

from .io import digest, save_json
from .paper_readout_v25 import BASELINE, CLOSURE


NSC_VIEW = """
    SELECT n.*, e.src AS v24_source,
           CASE WHEN e.src IS NOT NULL THEN 'v24_exact'
                WHEN l.alias IS NOT NULL THEN 'competing_member_evidence'
                WHEN n.official_has_finite_pm THEN 'published_nsc_only_candidate'
                ELSE 'unresolved_association_or_pm'
           END AS inventory_state
    FROM supported n LEFT JOIN exact_links e ON n.id=e.alias
    LEFT JOIN (SELECT DISTINCT alias FROM nsc_links) l ON n.id=l.alias
"""

XIAO_VIEW = """
    SELECT x.*, e.src AS v24_source,
           CASE WHEN e.src IS NOT NULL THEN 'v24_exact'
                WHEN c.index_xiao IS NOT NULL THEN 'competing_member_evidence'
                ELSE 'no_exact_sdss_member'
           END AS inventory_state
    FROM xiao x LEFT JOIN accepted_links e USING(index_xiao)
    LEFT JOIN (SELECT DISTINCT index_xiao FROM candidate) c USING(index_xiao)
"""


def grouped_states(db, view_sql):
    db.execute(f"CREATE OR REPLACE VIEW input_identity_ledger AS {view_sql}")
    return dict(db.execute("""SELECT inventory_state,count(*)
                              FROM input_identity_ledger GROUP BY inventory_state""").fetchall())


def run(base, work):
    root = base/"joint"
    if digest(root/"catalogue/v22_catalogue_ownership_summary.json") != CLOSURE:
        raise ValueError("Wrong frozen catalogue")
    public = work/"public"
    nsc_path = public/"v25_alias_link_closure_summary.json"
    xiao_path = public/"v25_xiao_member_closure_summary.json"
    nsc_prior, xiao_prior = (json.loads(f.read_text()) for f in (nsc_path, xiao_path))
    if any(s["closure_sha256"] != CLOSURE for s in (nsc_prior, xiao_prior)):
        raise ValueError("Different frozen source set")
    if nsc_prior["registration_sha256"] != xiao_prior["registration_sha256"]:
        raise ValueError("Different origin registration")
    if nsc_prior["duplicate_alias_rows"]:
        raise ValueError("Resolve repeated published NSC alias rows before one-row inventory")
    results = {}
    for name, path, sql, expected, matched in (
        ("nsc", work/"private_alias_closure/private_alias_inventory.duckdb", NSC_VIEW,
         nsc_prior["supported_unique_alias"], nsc_prior["secure_one_to_one_nsc_baseline"]),
        ("xiao", work/"private_xiao_linkage/comparison.duckdb", XIAO_VIEW,
         xiao_prior["xiao_common_footprint_rows"], xiao_prior["exact_baseline_pairs"]),
    ):
        with duckdb.connect(str(path), config={"threads":"6", "memory_limit":"22GB"}) as db:
            counts = grouped_states(db, sql)
            if sum(counts.values()) != expected or counts.get("v24_exact", 0) != matched:
                raise ValueError(f"{name} identity states do not close")
            db.execute("checkpoint")
            results[name] = dict(parent=expected, states=counts)
    save_json(public/"v25_mother_inventory_states_summary.json", dict(
        baseline=BASELINE, closure_sha256=CLOSURE,
        registration_sha256=nsc_prior["registration_sha256"],
        inputs_sha256={f.name:digest(f) for f in (nsc_path,xiao_path)},
        catalogues=results, slurm_job=os.environ["SLURM_JOB_ID"],
        scope="One mutually exclusive inventory state per published input identity/row. "
              "Exact associations are links to the frozen v2.4 physical-source index. Other states await "
              "cross-catalogue identity resolution and do not estimate a unique physical-source union."))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    p.add_argument("work", type=Path)
    a = p.parse_args()
    if not os.getenv("SLURM_JOB_ID") or int(os.environ["SLURM_CPUS_PER_TASK"]) < 6:
        p.error("Use the assigned Slurm CPUs")
    run(a.base, a.work)
