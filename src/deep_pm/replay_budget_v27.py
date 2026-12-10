"""Summarize measured replay exposure separately from a historical cost comparator."""
import json
from pathlib import Path
import subprocess

from .io import digest, save_json
from .reference_visits_v26 import read


def summarize(catalogue, historical_fits, historical_draws, modes, draws_node_hours, charged, reserved):
    active = {int(row["component"]) for row in catalogue["counts"] if not row["is_holdout"]}
    old = sum(row["n"] for row in modes["known_ground_states"])
    reference = sum(row["visits"] for row in catalogue["counts"] if not row["is_holdout"])
    fit_cost = historical_fits["paid_source_node_hours"]
    comparison = fit_cost + draws_node_hours + reserved
    return dict(affected_old_components=sorted(active), baseline_finite_solutions=old,
                admitted_training_visits_to_remove=reference, historical_source_node_hours=fit_cost,
                historical_source_input_bytes=historical_fits["normalized_input_bytes_of_closed_cores"],
                comparable_reference_draws=sum(b-a for a,b in
                                               (r["interval"] for r in historical_draws["ranges"])),
                historical_reference_draw_node_hours=draws_node_hours,
                cumulative_node_hours_charged=charged, authorized_node_hours=40.,
                reserve_node_hours=reserved, actual_balance=40.-charged,
                historical_subtotal_with_reserve=comparison,
                gap_at_historical_rate=max(0., comparison-(40.-charged)),
                scope=("Historical work includes 85.86 million research fits and source selection, "
                       "plus previously distributed draws. Separate from a new-model forecast. "
                       "Full reference preparation, robust solution, revised membership and "
                       "full-footprint identity closure are additional work."))


def billed_hours(identifiers):
    charged = 0
    wanted = set(identifiers)
    seen = set()
    ids = sorted(wanted)
    for start in range(0, len(ids), 100):
        result = subprocess.run(["sacct","-nPX","-j",",".join(ids[start:start+100]),"-o",
                                 "JobIDRaw,ElapsedRaw,AllocTRES"],
                                text=True, capture_output=True, check=True)
        for line in result.stdout.splitlines():
            job, seconds, tres, *_ = line.split("|")
            if job not in wanted or job in seen:
                raise ValueError("Unexpected parent allocation")
            seen.add(job)
            fields = dict(k.split("=", 1) for k in tres.split(",") if k)
            if int(seconds) and "billing" not in fields:
                raise ValueError("Slurm accounting has not reported billing units")
            charged += int(seconds)*int(fields.get("billing", 0))
    if seen != wanted:
        raise ValueError("Incomplete parent accounting")
    return charged/(256*3600)


def run(base, archive):
    stage = base/"v2.7"
    source = {"census":stage/"public/v27_full_reference_amendment_summary.json",
              "parity":stage/"public/v27_replay_cost_and_parity_summary.json",
              "fits":archive/"v24_all_fit_allocations_summary.json",
              "draws":archive/"v24_main_distributed_draws_summary.json"}
    v26=(base/"v2.6/private_allocations.txt").read_text().split()
    v27=(base/"v2.7/private_allocations.txt").read_text().split()
    if len(set(v26+v27)) != len(v26+v27):
        raise ValueError("V26 and v27 contain overlapping parent allocations")
    frozen = {k:read(p) for k,p in source.items()}
    old_draw_hours = billed_hours([r["job"] for r in frozen["draws"]["ranges"]])
    usage = billed_hours(v26+v27)
    answer = summarize(frozen["census"], frozen["fits"], frozen["draws"], frozen["parity"],
                       old_draw_hours, usage, 2.)
    save_json(stage/"public/v27_historical_replay_cost_summary.json",
              dict(answer, inputs={k:digest(p) for k,p in source.items()}))


if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base",type=Path)
    parser.add_argument("archive",type=Path)
    options=parser.parse_args()
    run(options.base,options.archive)
