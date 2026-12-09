"""Partition the frozen, globally de-duplicated C0 reference sample for v2.6."""
import json
import os
from pathlib import Path
from time import monotonic

import duckdb

from .io import digest, save_json
from .paper_readout_v25 import CLOSURE


def run(base):
    root = base / "v2.4/joint"
    work = base / "v2.6"
    closure = root / "catalogue/v22_catalogue_ownership_summary.json"
    if digest(closure) != CLOSURE:
        raise ValueError("Changed v2.4 catalogue")
    plan = root / "registration/private_full_coordinate_plan.json"
    graph = root / "graph"
    binding = graph / "private_input_binding.json"
    if json.loads(binding.read_text())["plan_sha256"] != digest(plan):
        raise ValueError("Graph and core registry disagree")
    ticket = dict(closure=CLOSURE, plan=digest(plan), reference_inputs=digest(binding),
                  graph=digest(graph/"v22_global_graph_summary.json"), code=digest(Path(__file__)))
    dest = work / "reference-intake"
    marker = dest / "receipt.json"
    if marker.exists():
        if json.loads(marker.read_text())["ticket"] != ticket:
            raise ValueError("Changed reference selection")
        return
    start = monotonic()
    stage = work / ("reference-intake-" + os.environ["SLURM_JOB_ID"])
    stage.mkdir()
    db = duckdb.connect(str(graph / "reference.duckdb"), read_only=True)
    db.execute("SET threads=" + os.environ["SLURM_CPUS_PER_TASK"])
    db.execute("SET memory_limit='8GB'")
    db.execute("SET partitioned_write_max_open_files=32")
    db.execute(f"SET temp_directory='{stage}/spill'")
    # Select all independent galaxies, retaining a stable 1/128 of physical
    # TRAINING identities for the mechanism diagnostics. Keep all their visits.
    sql = """FROM clean c LEFT JOIN group_map g USING ("group")
             WHERE c.is_holdout OR starts_with(sha256('v26-colour:' || c.reference),'00')
                OR starts_with(sha256('v26-colour:' || c.reference),'01')"""
    db.execute(f"""COPY (SELECT c.*,coalesce(g.component,-1) AS component {sql}
                   ORDER BY source_core) TO '{stage}/cores'
                   (FORMAT PARQUET, PARTITION_BY(source_core), COMPRESSION ZSTD)""")
    out = db.sql(f"""SELECT is_holdout, component,count(*) AS n,count(distinct reference) AS objects,
                 count(distinct source_core) AS cores FROM read_parquet('{stage}/cores/*/*.parquet')
                 GROUP BY ALL ORDER BY 1,2""").fetchdf()
    expected = db.sql(f"SELECT count(*) {sql}").fetchone()[0]
    if out.n.sum() != expected:
        raise ValueError("Reference partition row count mismatch")
    db.close()
    files = {str(f.relative_to(stage)):digest(f) for f in sorted((stage/"cores").glob("*/*.parquet"))}
    save_json(stage/"checksums.json",files)
    proof = dict(ticket=ticket, files=len(files), rows=expected, by_role_component=out.to_dict("records"),
                 private_checksums=digest(stage/"checksums.json"), elapsed_seconds=monotonic()-start,
                 job=os.environ["SLURM_JOB_ID"])
    save_json(stage/"receipt.json",proof)
    stage.rename(dest)
    save_json(work/"public/v26_reference_intake_summary.json",proof)


if __name__ == "__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Run on a Slurm compute node")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion")
