"""Trace complete physical-member changes in the registered four-core trial."""
import os
from pathlib import Path

import duckdb

from .incremental_catalogue_v26 import adjacent, registry
from .io import digest, save_json
from .mother_catalogue_v26 import open_mother
from .reference_visits_v26 import read


def run(base):
    work = base / "v2.7"
    trial = sorted((work / "full_core_trial").glob("*.parquet"))
    costs = work / "public/v27_full_core_cost_summary.json"
    frozen = read(costs)
    if set(digest(p) for p in trial) != {r["output"] for r in frozen["records"]}:
        raise ValueError("Different trial source records")
    root = base / "v2.4/joint"
    entries, axes = registry(root)
    names = {p.stem for p in trial}
    around = {k for i, e in enumerate(entries) if e["core"] in names for k in adjacent(entries, axes, i)}
    claims = []
    for k in sorted(around):
        p = root / "catalogue/index" / k / "claims.parquet"
        if digest(p) != read(p.parent / "private_index_receipt.json")["files"][p.name]:
            raise ValueError("Changed legacy claim")
        claims.append(str(p))
    with open_mother(base) as db:
        db.execute("SET threads=12")
        db.execute("SET memory_limit='40GB'")
        db.execute("SET temp_directory=?", [os.environ["TMPDIR"]])
        db.execute("CREATE TEMP TABLE targets AS SELECT DISTINCT member_sha,unnest(ids) id FROM read_parquet(?)",
                   [[str(p) for p in trial]])
        db.execute("CREATE TEMP TABLE old_claim AS SELECT m.member_sha256 AS previous_key, c.detection_id AS id FROM read_parquet(?) c JOIN m0.accepted m USING(src) SEMI JOIN targets t ON t.id=c.detection_id", [claims])
        # Look up the signed native increment files in the local measurement halo.
        # Test exact physical member sets against the global final decision below.
        files = [str(base/"v2.6"/folder/(k+".parquet")) for k in sorted(around) for folder in ("incremental","boundary")]
        db.execute("""CREATE TEMP TABLE possible AS SELECT DISTINCT previous_key,id FROM
                   (SELECT member_key AS previous_key,unnest(ids) AS id FROM read_parquet(?,union_by_name=true)
                   WHERE status='finite_candidate') z SEMI JOIN targets USING(id)""", [files])
        db.execute("INSERT INTO old_claim SELECT previous_key,id FROM possible SEMI JOIN incremental_solutions s ON s.member_key=possible.previous_key")
        db.execute("""CREATE TEMP TABLE links AS SELECT DISTINCT member_sha,previous_key FROM targets JOIN old_claim USING(id)""")
        db.execute("""CREATE TEMP TABLE changes AS WITH n AS (SELECT member_sha,count(*) AS old_count FROM links GROUP BY 1),
             m AS (SELECT previous_key,count(*) AS new_count FROM links GROUP BY 1),
             branch AS (SELECT member_sha,max(new_count) AS track_count FROM links JOIN m USING(previous_key) GROUP BY 1)
             SELECT DISTINCT member_sha,CASE WHEN l.previous_key=member_sha THEN 'exact_members'
             WHEN n.old_count>1 THEN 'members_of_multiple_prior_sources'
             WHEN branch.track_count>1 THEN 'one_prior_source_in_multiple_trial_tracks'
             WHEN n.old_count=1 THEN 'changed_members_one_to_one'
             ELSE 'no_local_closed_prior_members' END category
             FROM (SELECT DISTINCT member_sha FROM targets) t LEFT JOIN n USING(member_sha)
             LEFT JOIN branch USING(member_sha) LEFT JOIN links l USING(member_sha)""")
        if db.sql("SELECT count(*)-count(DISTINCT member_sha) FROM changes").fetchone()[0]:
            raise ValueError("Contradictory explanations of target membership")
        rows = db.sql("SELECT category,count(*) AS sources FROM changes GROUP BY 1").fetchdf()
        multi = db.sql("SELECT count(*) FROM (SELECT id FROM targets GROUP BY 1 HAVING count(DISTINCT member_sha)>1)").fetchone()[0]
        old = db.sql("SELECT count(DISTINCT previous_key) FROM links").fetchone()[0]
    save_json(work / "public/v27_native_membership_transition_summary.json",
              dict(trial_sha=digest(costs), cores=len(trial), neighbouring_claim_origins=len(around),
                   categories=rows.to_dict("records"), prior_identities=old, shared_trial_detections=multi,
                   scope="All finite and one-position trials in four preselected cores; prior globally accepted candidates from these physical input neighbourhoods. Overlaps are measured by detection identity."))


if __name__ == "__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Use Slurm")
    run(Path(os.environ["PSCRATCH"]) / "deep-proper-motion")
